# The choice of the Dynare preprocessor binary (environment variable DYNARE_PREPROCESSOR), the
# messages of a failed preprocessing, and the repairs of the invalid JSON that the preprocessor
# writes in some cases (src/DynarePreprocessor.jl, src/preprocessor_json.jl). The values the
# repairs give are those that MATLAB Dynare 7.2 uses: they were read in the driver.m that the 7.2
# preprocessor writes (MATLAB output) for the .mod texts of this file (generated 2026-12-22 by
# writing each text to a file and running <dynare>/preprocessor/dynare-preprocessor on it), and
# are quoted beside each check. Each repair testset also checks that the repair was needed (the
# preprocessor's raw JSON is repaired by that repair). Runs with either binary (with
# DYNARE_PREPROCESSOR set, it is assumed to be Dynare 7.2's).
using Dynare
using Test
include(joinpath(@__DIR__, "parity", "preprocessor_binary.jl"))   # PP_72, PP_JULIA_SYNTAX

const PPT_MODEL = """
var y c k a h b;
varexo e u;
parameters beta rho alpha delta theta psi tau;
alpha = 0.36; rho = 0.95; tau = 0.025; beta = 0.99; delta = 0.025; psi = 0; theta = 2.95;
model;
c*theta*h^(1+psi)=(1-alpha)*y;
k = beta*(((exp(b)*c)/(exp(b(+1))*c(+1)))*(exp(b(+1))*alpha*y(+1)+(1-delta)*k));
y = exp(a)*(k(-1)^alpha)*(h^(1-alpha));
k = exp(b)*(y-c)+(1-delta)*k(-1);
a = rho*a(-1)+tau*b(-1) + e;
b = tau*a(-1)+rho*b(-1) + u;
end;
initval;
y = 1.08068253095672; c = 0.80359242014163; h = 0.29175631001732; k = 11.08360443260358; a = 0; b = 0; e = 0; u = 0;
end;
"""

# writes name.mod in tmp, runs the preprocessor only, returns the statements of its JSON as
# Dynare.jl reads them
function ppt_statements(tmp, name, text)
    write(joinpath(tmp, name * ".mod"), text)
    redirect_stdout(devnull) do
        Dynare.dynare_preprocess(joinpath(tmp, name * ".mod"), Any[])
    end
    return Dynare.read_preprocessor_json(joinpath(tmp, name, "model", "json", "modfile.json"))["statements"]
end
ppt_statement(statements, name) = only(s for s in statements if s["statementName"] == name)

# the repairs that the raw JSON of model `name` needed (src/preprocessor_json.jl)
ppt_repairs(tmp, name) =
    unique(Dynare.repair_preprocessor_json(read(joinpath(tmp, name, "model", "json", "modfile.json"), String))[2])

function ppt_dynare(tmp, name, text)
    write(joinpath(tmp, name * ".mod"), text)
    return redirect_stdout(devnull) do
        cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)
    end
end

@testset "Dynare preprocessor: binary, messages, JSON repairs" begin
    @testset "the binary" begin
        withenv("DYNARE_PREPROCESSOR" => nothing) do
            @test !Dynare.external_preprocessor()
            @test Dynare.preprocessor_path() == Dynare.DynarePreprocessor_jll.dynare_preprocessor_path
        end
        mktempdir() do tmp
            missing_file = joinpath(tmp, "no-such-preprocessor")
            withenv("DYNARE_PREPROCESSOR" => missing_file) do
                @test Dynare.external_preprocessor()
                e = try Dynare.preprocessor_path(); nothing catch err; err end
                @test e isa ErrorException && occursin("no such file", e.msg) && occursin(missing_file, e.msg)
                # dynare() raises it before anything runs
                write(joinpath(tmp, "m.mod"), PPT_MODEL)
                @test_throws ErrorException cd(() -> dynare(joinpath(tmp, "m.mod")), tmp)
            end
            notexec = joinpath(tmp, "not-executable")
            write(notexec, "")
            chmod(notexec, 0o644)
            withenv("DYNARE_PREPROCESSOR" => notexec) do
                e = try Dynare.preprocessor_path(); nothing catch err; err end
                @test e isa ErrorException && occursin("not executable", e.msg)
            end
            if Sys.isunix()
                # an external binary that fails: its message reaches the user, with the binary
                fake = joinpath(tmp, "fake-preprocessor")
                write(fake, "#!/bin/sh\necho 'Starting preprocessing of the model file ...'\n" *
                            "echo 'ERROR: m.mod: line 3, cols 7-9: syntax error, unexpected IDENTIFIER'\nexit 1\n")
                chmod(fake, 0o755)
                withenv("DYNARE_PREPROCESSOR" => fake) do
                    ctx = redirect_stdout(devnull) do
                        redirect_stderr(devnull) do
                            cd(() -> dynare(joinpath(tmp, "m.mod")), tmp)
                        end
                    end
                    @test ctx == []
                    msg = pp_last_error_message()
                    @test occursin("ERROR: m.mod: line 3, cols 7-9: syntax error", msg)
                    @test occursin(fake, msg) && occursin("DYNARE_PREPROCESSOR", msg)
                    @test Dynare.last_preprocessor_error().status == 1
                end
                # a relative path is taken from the current folder (the preprocessor runs in the
                # folder of the .mod file)
                mkdir(joinpath(tmp, "sub"))
                write(joinpath(tmp, "sub", "m.mod"), PPT_MODEL)
                cd(tmp) do
                    withenv("DYNARE_PREPROCESSOR" => "fake-preprocessor") do
                        @test Dynare.preprocessor_path() == abspath("fake-preprocessor")
                        ctx = redirect_stdout(devnull) do
                            redirect_stderr(() -> dynare(joinpath("sub", "m.mod")), devnull)
                        end
                        @test ctx == [] && occursin("ERROR: m.mod: line 3", pp_last_error_message())
                    end
                end
            end
        end
    end

    mktempdir() do tmp
        @testset "a preprocessor error: the message with its line and columns" begin
            ctx = redirect_stderr(devnull) do
                ppt_dynare(tmp, "syntax_err", PPT_MODEL * "stoch_simul(order=1, no_such_option);\n")
            end
            @test ctx == []
            msg = pp_last_error_message()
            @test occursin(r"syntax_err.mod: line \d+, cols? \d+", msg) && occursin("syntax error", msg)
            @test occursin("binary: ", msg)
            # a run that succeeds clears it
            @test ppt_dynare(tmp, "ok", PPT_MODEL * "shocks; var e; stderr 0.01; var u; stderr 0.01; end;\n") isa Dynare.Context
            @test Dynare.last_preprocessor_error() === nothing
        end

        @testset "json_inf (DYNARE_BUGS.md #231): a bare Inf" begin
            # driver.m: options_.mode_check.neighbourhood_size = Inf; / = -Inf; options_.dsge_var = Inf;
            st = ppt_statements(tmp, "j_inf", PPT_MODEL * "varobs y;\nestimated_params; alpha, normal_pdf, .3, .05; end;\n" *
                                "estimation(datafile=d, mode_check, mode_check_neighbourhood_size=Inf, dsge_var=inf, mh_replic=0);\n" *
                                "estimation(datafile=d, mode_check, mode_check_neighbourhood_size=-Inf, mh_replic=0);\n")
            @test ppt_repairs(tmp, "j_inf") == ["json_inf (#231)"]
            est = [s for s in st if s["statementName"] == "estimation"]
            @test est[1]["options"]["mode_check.neighbourhood_size"] === Inf
            @test est[1]["options"]["dsge_var"] === Inf
            @test est[2]["options"]["mode_check.neighbourhood_size"] === -Inf
        end

        @testset "json_number (#620): numbers as typed" begin
            # driver.m: options_.mh_jscale = .3; options_.mode_check.neighbourhood_size = 1.;
            st = ppt_statements(tmp, "j_num", PPT_MODEL * "varobs y;\nestimated_params; alpha, normal_pdf, .3, .05; end;\n" *
                                "estimation(datafile=d, mh_jscale=.3, mode_check, mode_check_neighbourhood_size=1., mh_replic=0);\n")
            @test ppt_repairs(tmp, "j_num") == ["json_number (#620)"]
            o = ppt_statement(st, "estimation")["options"]
            @test o["mh_jscale"] == 0.3
            @test o["mode_check.neighbourhood_size"] == 1.0
            # (a leading zero, as JSON forbids it)
            @test Dynare.parse_preprocessor_json("""{"a": 010, "b": [01, -.5e1]}""") == Dict{String, Any}("a" => 10, "b" => Any[1, -5.0])
        end

        @testset "json_bound_expression (#863): an estimated_params_bounds bound that is an expression" begin
            # driver.m: estim_params_.corrx(tmp1,4) = (-0.5); estim_params_.corrx(tmp1,5) = 0.5;
            text = PPT_MODEL * "shocks; var e; stderr 0.01; var u; stderr 0.01; end;\n" *
                   "estimated_params; alpha, .3, normal_pdf, .3, .05; corr e, u, 0.1, normal_pdf, 0, 0.2; end;\n" *
                   "estimated_params_bounds; corr e, u, -0.5, 0.5; end;\n"
            b = only(ppt_statement(ppt_statements(tmp, "j_bound", text), "estimated_params_bounds")["params"])
            @test ppt_repairs(tmp, "j_bound") == ["json_bound_expression (#863)"]
            @test b["lower_bound"] == "(-0.5)" && b["upper_bound"] == 0.5
            ctx = ppt_dynare(tmp, "j_bound2", text)
            @test ctx isa Dynare.Context
            if ctx isa Dynare.Context
                ep = ctx.work.estimated_parameters
                k = findfirst(!=("alpha"), ep.name)
                @test ep.lower_bound[k] == -0.5 && ep.upper_bound[k] == 0.5
            end
        end

        @testset "json_bare_name (#304): an option value written unquoted" begin
            # driver.m: options_.plot_shock_decomp.colormap = jet;
            st = ppt_statements(tmp, "j_name", PPT_MODEL * "varobs y;\nshock_decomposition(colormap=jet) y;\n")
            @test ppt_repairs(tmp, "j_name") == ["json_bare_name (#304)"]
            @test ppt_statement(st, "shock_decomposition")["options"]["plot_shock_decomp.colormap"] == "jet"
        end

        @testset "json_backslash (#303): a backslash in an equation tag" begin
            # MATLAB keeps the tag's text as typed: M_.equations_tags = { 1 , 'name' , '$\Delta \beta c$' ; ...}
            text = replace(PPT_MODEL, "c*theta*h^(1+psi)" => "[name='\$\\Delta \\beta c\$'] c*theta*h^(1+psi)") *
                   "shocks; var e; stderr 0.01; var u; stderr 0.01; end;\nstoch_simul(order=1, irf=0);\n"
            ctx = ppt_dynare(tmp, "j_tag", text)
            @test ctx isa Dynare.Context
            @test ppt_repairs(tmp, "j_tag") == ["json_backslash (#303)"]
            j = Dynare.read_preprocessor_json(joinpath(tmp, "j_tag", "model", "json", "modfile.json"))
            @test j["model"][1]["tags"]["name"] == "\$\\Delta \\beta c\$"
        end

        @testset "json_planner_options (#626): the options of evaluate_planner_objective" begin
            # driver.m: options_.ramsey.periods = 200; options_.ramsey.drop = 20; before the call
            text = replace(PPT_MODEL, "k = beta*(((exp(b)*c)/(exp(b(+1))*c(+1)))*(exp(b(+1))*alpha*y(+1)+(1-delta)*k));\n" => "") *
                   "shocks; var e; stderr 0.01; var u; stderr 0.01; end;\nplanner_objective ln(c)-theta*h;\n" *
                   "ramsey_model(planner_discount=0.99);\nstoch_simul(order=1, irf=0);\n"
            for (options, expected) in (("periods=200", Dict{String, Any}("ramsey.periods" => 200)),
                                        ("drop=20", Dict{String, Any}("ramsey.drop" => 20)),
                                        ("periods=200, drop=20", Dict{String, Any}("ramsey.periods" => 200, "ramsey.drop" => 20)))
                st = ppt_statements(tmp, "j_planner", text * "evaluate_planner_objective($options);\n")
                @test ppt_repairs(tmp, "j_planner") == ["json_planner_options (#626)"]
                @test ppt_statement(st, "evaluate_planner_objective")["options"] == expected
                @test [s["statementName"] for s in st][end-1:end] == ["stoch_simul", "evaluate_planner_objective"]
            end
            # twice, one of them without options; no option, nothing to repair
            st = ppt_statements(tmp, "j_planner2", text * "evaluate_planner_objective(drop=20);\nevaluate_planner_objective;\n" *
                                                   "evaluate_planner_objective(periods=200);\n")
            @test [get(s, "options", nothing) for s in st if s["statementName"] == "evaluate_planner_objective"] ==
                  [Dict{String, Any}("ramsey.drop" => 20), nothing, Dict{String, Any}("ramsey.periods" => 200)]
            ppt_statements(tmp, "j_planner3", text * "evaluate_planner_objective;\n")
            @test isempty(ppt_repairs(tmp, "j_planner3"))
        end

        @testset "json_model_comparison (#625): the models of model_comparison" begin
            # driver.m: ModelNames_ = { ModelNames_{:} 'm1'}; ModelPriors_ = [ ModelPriors_ ; 0.5]; (1 for a model without a prior);
            # options_.mc_marginal_density = 'modifiedharmonicmean';
            st = ppt_statements(tmp, "j_compare", PPT_MODEL * "model_comparison m1(0.5) m2(.25), m3;\nmodel_comparison m1;\n" *
                                "model_comparison(marginal_density = modifiedharmonicmean) 'm1.mod' '../x\\y/m2'(2);\n")
            @test ppt_repairs(tmp, "j_compare") == ["json_model_comparison (#625)"]
            compare = [s for s in st if s["statementName"] == "model_comparison"]
            models(s) = [(m["name"], m["prior"]) for m in s["filename_list"]]
            @test models(compare[1]) == [("m1", "0.5"), ("m2", ".25"), ("m3", "1")]
            @test models(compare[2]) == [("m1", "1")]
            @test models(compare[3]) == [("m1.mod", "1"), ("../x\\y/m2", "2")]
            @test compare[3]["options"] == Dict{String, Any}("mc_marginal_density" => "modifiedharmonicmean")
            # as MATLAB's preprocessor would write it if it were JSON: nothing to repair
            s = """{"filename_list": [{"name": "m1", "prior": "0.5"}]}"""
            @test isempty(Dynare.repair_preprocessor_json(s)[2])
        end

        @testset "json_matched_irfs (#450): matched_irfs and matched_irfs_weights" begin
            # driver.m: M_.matched_irfs = [M_.matched_irfs; {'c', 'u', {3:3, (-0.5), 1; }}];
            # M_.matched_irfs = [M_.matched_irfs; {'y', 'e', {1:1, 0.20, 360; 2:4, xx, 1e3; }}];
            # M_.matched_irfs_weights = {}; M_.matched_irfs_weights = [M_.matched_irfs_weights; {'y', 1, 'e', 'c', 2, 'u', 0.3}];
            st = ppt_statements(tmp, "j_irfs", PPT_MODEL * "varobs y c;\nmatched_irfs; var y; varexo e; periods 1, 2:4; values 0.20, (xx); " *
                                "weights 360, 1e3; var c; varexo u; periods 3; values -0.5; end;\n" *
                                "matched_irfs_weights(overwrite); y(1), e, c(2), u, 0.3; end;\n")
            @test ppt_repairs(tmp, "j_irfs") == ["json_matched_irfs (#450)"]
            m = ppt_statement(st, "matched_irfs")
            @test m["overwrite"] == false
            entry(p1, p2, v, w) = Dict{String, Any}("period1" => p1, "period2" => p2, "value" => v, "weight" => w)
            @test [(c["var"], c["varexo"], c["periods_values_weights"]) for c in m["contents"]] ==
                  [("c", "u", [entry(3, 3, "(-0.5)", "1")]), ("y", "e", [entry(1, 1, "0.20", "360"), entry(2, 4, "xx", "1e3")])]
            w = ppt_statement(st, "matched_irfs_weights")
            @test w["overwrite"] == true
            @test only(w["contents"]) == Dict{String, Any}("endo1" => "y", "periods1" => "1", "exo1" => "e", "endo2" => "c", "periods2" => "2",
                                                           "exo2" => "u", "weight" => "0.3")
            # as the preprocessor would write it if it were JSON: nothing to repair
            s = """{"a": [{"period1": 1, "period2": 4, "value": "xx"}, {"endo1": "y", "periods1": "1", "exo1": "e", "endo2": "c"}]}"""
            @test isempty(Dynare.repair_preprocessor_json(s)[2])
        end

        @testset "what can't be repaired: the first error, with the file" begin
            e = try Dynare.parse_preprocessor_json("""{"a": {{"b": 1}}}""", file = "x.json"); nothing catch err; err end
            @test e isa ErrorException && occursin("x.json", e.msg) && occursin("invalid JSON", e.msg)
            # valid JSON is read as before, even when it holds the words the repairs look for
            s = """{"name": "Inf", "rhs": "a*.5 + Inf", "x": 1.5e-3}"""
            @test Dynare.parse_preprocessor_json(s) == Dict{String, Any}("name" => "Inf", "rhs" => "a*.5 + Inf", "x" => 1.5e-3)
        end

        @testset "preprocessor_accepts: the two properties that tell the binaries apart" begin
            @test Dynare.preprocessor_accepts(PP_PROBE)
            @test !Dynare.preprocessor_accepts("model; y = ; end;\n")
            skew = PP_PROBE * "shocks; var e; stderr 0.01; skew e = 0.2; end;\n"
            nonstationary = PP_PROBE * "shocks; var e; stderr 0.01; end;\nstoch_simul(order = 1, nonstationary);\n"
            @test Dynare.preprocessor_accepts(skew) == PP_72
            @test Dynare.preprocessor_accepts(nonstationary) == PP_JULIA_SYNTAX
            withenv("DYNARE_PREPROCESSOR" => nothing) do
                # the pinned build (julia-7.0.0): older than Dynare 7.0, with the Julia-only syntax
                @test !Dynare.preprocessor_accepts(skew)
                @test Dynare.preprocessor_accepts(nonstationary)
            end
            # a binary accepts at least one of the two (the build of preprocessor/ both)
            @test PP_72 || PP_JULIA_SYNTAX
        end

        @testset "skew in a shocks block" begin
            text = PPT_MODEL * "shocks; var e; stderr 0.01; skew e = 0.2; var u; stderr 0.01; end;\n"
            if PP_72
                # the 7.2 preprocessor writes the skewness list: Dynare.jl's error
                e = try ppt_dynare(tmp, "j_skew", text); nothing catch err; err end
                @test e !== nothing && occursin("skew is not supported by Dynare.jl", sprint(showerror, e))
            else
                # DynarePreprocessor_jll rejects skew (a syntax error)
                @test redirect_stderr(() -> ppt_dynare(tmp, "j_skew", text), devnull) == []
                @test occursin("syntax error", pp_last_error_message())
            end
            # the handler, whatever the binary: an error for a nonzero skewness, nothing for 0
            ctx = ppt_dynare(tmp, "j_noskew", PPT_MODEL * "shocks; var e; stderr 0.01; var u; stderr 0.01; end;\n")
            field(v) = Dict{String, Any}("statementName" => "shocks", "overwrite" => false, "variance" => Any[],
                                         "stderr" => Any[], "covariance" => Any[], "correlation" => Any[],
                                         "skewness" => Any[Dict{String, Any}("name" => "e", "name2" => "e", "name3" => "e", "skewness" => v)])
            e = try Dynare.shocks!(ctx, field("0.2")); nothing catch err; err end
            @test e !== nothing && occursin("skew is not supported by Dynare.jl", sprint(showerror, e))
            @test (Dynare.shocks!(ctx, field("0")); true)
        end

        @testset "skew in estimated_params, estimated_params_init, estimated_params_bounds" begin
            # the 7.2 preprocessor writes a skew line as {"var": <shock>, "type": "skewness"}, which
            # must not be read as a standard deviation
            ctx = ppt_dynare(tmp, "j_noskew2", PPT_MODEL * "shocks; var e; stderr 0.01; var u; stderr 0.01; end;\n")
            skew = Dict{String, Any}("var" => "e", "type" => "skewness", "init_val" => "0.1", "lower_bound" => "(-0.5)",
                                     "upper_bound" => 0.5, "prior_distribution" => 3, "mean" => "0", "std" => "0.2",
                                     "p3" => "NaN", "p4" => "NaN", "jscale" => "NaN")
            for (f, block) in ((Dynare.parse_estimated_parameters!, "estimated_params"),
                               (Dynare.parse_estimated_parameter_init!, "estimated_params_init"),
                               (Dynare.estimated_params_bounds!, "estimated_params_bounds"),
                               (Dynare.estimated_params_remove!, "estimated_params_remove"))
                e = try f(ctx, Dict{String, Any}("statementName" => block, "params" => Any[skew])); nothing catch err; err end
                @test e !== nothing && occursin("$block: skew e is not supported by Dynare.jl", sprint(showerror, e))
            end
            text = PPT_MODEL * "shocks; var e; stderr 0.01; var u; stderr 0.01; end;\n" *
                   "estimated_params; alpha, .3, normal_pdf, .3, .05; end;\nestimated_params_bounds; skew e, -0.5, 0.5; end;\n"
            if PP_72
                # (the #863 trigger: the bound (-0.5) is repaired, then the error)
                e = try ppt_dynare(tmp, "j_skew_bounds", text); nothing catch err; err end
                @test e !== nothing && occursin("estimated_params_bounds: skew e is not supported by Dynare.jl", sprint(showerror, e))
            else
                @test redirect_stderr(() -> ppt_dynare(tmp, "j_skew_bounds", text), devnull) == []
            end
        end

        @testset "Julia-only syntax of DynarePreprocessor_jll" begin
            # initval after endval (commit e4ba4611): the 7.2 preprocessor's error
            text = PPT_MODEL * "endval; y = 1.08068253095672; c = 0.80359242014163; h = 0.29175631001732; k = 11.08360443260358; end;\n" *
                   "initval; a = 0; end;\n"
            ctx = redirect_stderr(() -> ppt_dynare(tmp, "j_order", text), devnull)
            if !PP_JULIA_SYNTAX
                @test ctx == []
                @test occursin("an 'initval' block cannot appear after an 'endval' block", pp_last_error_message())
            else
                @test ctx isa Dynare.Context
            end
        end
    end
end

# The block shock_paths (Dynare 7.0 and later): its JSON is invalid (#409) and lacks the lags of prev.x and learnt_in(...).x
@testset verbose = true "the block shock_paths" begin
    mktempdir() do tmp
        PPT_PATHS = "shock_paths;\nvar e; periods 1, 2:3, 4:end; values 0.001 + rho/100, self.e(-1)*.5, 2.*initval.e;\n" *
                    "exogenize c; periods 2; values 0.8; endogenize u; end;\n"
        PPT_PATHS_EE = PPT_PATHS *
                       "shock_paths(learnt_in = 3); var e; periods 3:10; values prev.e(+1) + self.e(-1)*learnt_in(1).e(-2) - prev.e; end;\n" *
                       "shock_paths(learnt_in = 2001Q1+3); var u; periods 2002Q1:end; values learnt_in(2001Q2+1).e(-1) + prev.u; end;\n" *
                       "perfect_foresight_with_expectation_errors_setup(periods = 20, first_simulation_period = 2001Q1);\n" *
                       "perfect_foresight_with_expectation_errors_solver;\n"
        paths(statements) = filter(s -> s["statementName"] == "shock_paths", statements)
        @testset "the repair, on the texts of Dynare 7.2's preprocessor" begin
            raw = """[{"statementName": "shock_paths", "learnt_in": 1, "overwrite": false, "exo_paths": [{"var": "e", "values": [{"period1" :1, "period2" :1", "value": "0.1+rho"}, {"period1" :"dates('2002Q1')", "period2" :"dates('2002Q3')+1"", "value": "x"}, {"period1" :4, "period2" :"end"", "value": "2.*initval.e"}]}], "controlled_paths": []}]"""
            @test_throws Exception Dynare.JSON.parse(raw)
            @test last(Dynare.repair_preprocessor_json(raw)) == ["json_shock_paths (#409)"]
            v = Dynare.parse_preprocessor_json(raw)[1]["exo_paths"][1]["values"]
            @test [(x["period1"], x["period2"], x["value"]) for x in v] ==
                  [(1, 1, "0.1+rho"), ("dates('2002Q1')", "dates('2002Q3')+1", "x"), (4, "end", "2.*initval.e")]
            # what is valid isn't touched
            valid = """{"a": .5, "values": [{"period1": 2, "period2": 5, "value": "1"}, {"period1": "p", "period2": "q", "value": "2"}]}"""
            text, repairs = Dynare.repair_preprocessor_json(valid)
            @test repairs == ["json_number (#620)"]
            @test text == replace(valid, ".5" => "0.5")
        end
        if PP_72
            @testset "a file with the block" begin
                s = paths(ppt_statements(tmp, "p_paths", PPT_MODEL * PPT_PATHS * "perfect_foresight_setup(periods = 20);\n"))
                raw = read(joinpath(tmp, "p_paths", "model", "json", "modfile.json"), String)
                @test_throws Exception Dynare.JSON.parse(raw)
                @test last(Dynare.repair_preprocessor_json(raw)) == ["json_shock_paths (#409)"]
                @test [(x["period1"], x["period2"]) for x in s[1]["exo_paths"][1]["values"]] == [(1, 1), (2, 3), (4, "end")]
            end
            @testset "the lags that the JSON leaves out" begin
                s = paths(ppt_statements(tmp, "p_paths_ee", PPT_MODEL * PPT_PATHS_EE))
                @test s[2]["exo_paths"][1]["values"][1]["value"] == "prev.e+self.e(-1)*learnt_in(1).e-prev.e"    # as the JSON has it
                ctx = redirect_stderr(() -> ppt_dynare(tmp, "p_paths_ee", PPT_MODEL * PPT_PATHS_EE), devnull)
                blocks = Dynare.shock_path_blocks(ctx)
                @test blocks[2].entries[1].text == "prev.e(1)+self.e(-1)*learnt_in(1).e(-2)-prev.e(0)"
                @test blocks[3].entries[1].text == "learnt_in(dates('2001Q2')+1).e(-1)+prev.u(0)"
            end
            @testset "a database: an error" begin
                text = PPT_MODEL * "database db;\nshock_paths; var e; periods 1; values db.foo(+1); end;\nperfect_foresight_setup(periods = 20);\n"
                e = try ppt_dynare(tmp, "p_database", text); nothing catch err; err end
                @test e !== nothing && occursin("values taken from a database", sprint(showerror, e))
            end
            @testset "an external function: an error" begin
                text = PPT_MODEL * "external_function(name = foo, nargs = 1);\nshock_paths; var e; periods 1; values foo(rho); end;\n" *
                       "perfect_foresight_setup(periods = 20);\n"
                e = try ppt_dynare(tmp, "p_external", text); nothing catch err; err end
                @test e !== nothing && occursin("the function foo", sprint(showerror, e))
            end
        else
            @testset "the preprocessor of DynarePreprocessor_jll" begin
                # it passes on a block that begins with exogenize as native lines: Dynare.jl's error
                text = PPT_MODEL * "shock_paths; exogenize c; periods 2; values 0.8; endogenize u; end;\nperfect_foresight_setup(periods = 20);\n"
                e = try ppt_dynare(tmp, "p_native", text); nothing catch err; err end
                @test e !== nothing && occursin("the block shock_paths is not known to the preprocessor in use", sprint(showerror, e))
                @test e !== nothing && occursin("DYNARE_PREPROCESSOR", sprint(showerror, e))
                # it stops on a stanza var at the start of a line (which it reads as a declaration)
                r = redirect_stderr(() -> ppt_dynare(tmp, "p_var", PPT_MODEL * PPT_PATHS * "perfect_foresight_setup(periods = 20);\n"), devnull)
                @test r == []
                @test occursin("Symbol e declared twice", pp_last_error_message())
                # the message then names the block and the preprocessor that it needs (DynarePreprocessorError, src/DynarePreprocessor.jl)
                @test occursin("the block shock_paths is not known to this preprocessor", pp_last_error_message())
                @test occursin("DYNARE_PREPROCESSOR", pp_last_error_message())
            end
        end
    end
end
