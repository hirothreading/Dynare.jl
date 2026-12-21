#!/usr/bin/env python3
"""Derives the reduced .mod files of the DSGE_mod decision-rule sweep (README.md), mechanically.

For each .mod file of ../../models/DSGE_mod (never edited: read only):
1. the macro processor of the Dynare 7.2 preprocessor expands it (`onlymacro savemacro`), in a
   temporary copy of its folder (so that @#include works);
2. the expanded text is split into statements (comments removed; Dynare blocks run to `end;`;
   any other line that doesn't start with a Dynare keyword or a `parameter = ...` assignment is
   inline MATLAB and is dropped);
3. kept, in their order, up to the first computing command (stoch_simul, estimation, simul,
   perfect_foresight_*, ramsey_policy, discretionary_policy, osr, ...): declarations (var, varexo,
   varexo_det, parameters, predetermined_variables, trend_var, log_trend_var, model_local_variable,
   change_type), parameter assignments, the model block (options use_dll, block, bytecode, mfs,
   cutoff, parallel_local_files dropped), steady_state_model, initval, shocks blocks without
   deterministic `periods`, planner_objective, ramsey_model, ramsey_constraints; a ramsey_policy
   becomes a ramsey_model with its planner_discount and instruments options. Everything else is dropped
   and counted in models/<id>/reduction.txt;
4. written as models/<id>/common.inc, and models/<id>/o<K>.mod = `@#include "common.inc"`, `steady;`,
   `stoch_simul(order=K, irf=0, periods=0, nograph, nomoments, noprint);` for K = 1, the order of the
   file's first stoch_simul (if it is 2 or 3), and 2 and 3 for a nonlinear model (not
   `model(linear)`).
Models that cannot be compared are listed in models.csv with the reason and get no .mod files:
an external <name>_steadystate.m file (Dynare.jl doesn't run MATLAB code), discretionary_policy
(missing in Dynare.jl), no varexo.

Usage: python3 make_models.py   (DYNARE_REF: Dynare 7.2 folder, default /Applications/Dynare/7.2-arm64).
Deterministic: the same snapshot gives the same files.
"""
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "..", "models", "DSGE_mod"))
LIST = os.path.normpath(os.path.join(HERE, "..", "..", "models", "DSGE_mod_survey", "list.txt"))
OUT = os.path.join(HERE, "models")
DYNARE_REF = os.environ.get("DYNARE_REF", "/Applications/Dynare/7.2-arm64")
PREPROCESSOR = os.path.join(DYNARE_REF, "preprocessor", "dynare-preprocessor")

BLOCKS = {"model", "steady_state_model", "initval", "endval", "histval", "shocks", "mshocks",
          "estimated_params", "estimated_params_init", "estimated_params_bounds",
          "estimated_params_remove", "observation_trends", "optim_weights", "osr_params_bounds",
          "verbatim", "conditional_forecast_paths", "moment_calibration", "irf_calibration",
          "shock_groups", "filter_initial_state", "occbin_constraints", "model_replace",
          "model_remove", "matched_moments", "ramsey_constraints", "generate_irfs", "init2shocks",
          "heteroskedastic_shocks", "svar_identification", "homotopy_setup", "epilogue",
          "pac_target_info", "model_options", "steady_state", "endval_learnt_in",
          "perfect_foresight_controlled_paths", "surprise_shocks", "learnt_in", "markov_switching",
          "deterministic_trends", "histval_file", "method_of_moments_params"}
DECLARATIONS = {"var", "varexo", "varexo_det", "parameters", "predetermined_variables",
                "trend_var", "log_trend_var", "model_local_variable", "change_type"}
CUT = {"stoch_simul", "estimation", "simul", "perfect_foresight_setup", "perfect_foresight_solver",
       "perfect_foresight_with_expectation_errors_setup", "perfect_foresight_with_expectation_errors_solver",
       "ramsey_policy", "discretionary_policy", "osr", "identification", "calib_smoother",
       "dynare_sensitivity", "extended_path", "occbin_solver", "forecast", "conditional_forecast",
       "shock_decomposition", "method_of_moments", "evaluate_planner_objective", "olr"}
# other Dynare statements (dropped wherever they are)
STATEMENTS = CUT | DECLARATIONS | {
    "steady", "check", "resid", "model_info", "write_latex_dynamic_model", "write_latex_static_model",
    "write_latex_original_model", "write_latex_steady_state_model", "write_latex_definitions",
    "write_latex_parameter_table", "write_latex_prior_table", "varobs", "planner_objective",
    "ramsey_model", "set_dynare_seed", "save_params_and_steady_state", "load_params_and_steady_state",
    "dynatype", "dynasave", "rplot", "model_diagnostics", "occbin_setup", "occbin_graph",
    "occbin_write_regimes", "options", "external_function", "smoother2histval", "histval_file",
    "initval_file", "plot_shock_decomposition", "realtime_shock_decomposition",
    "initial_condition_decomposition", "squeeze_shock_decomposition", "estimated_params_bounds",
    "unit_root_vars", "dsample", "prior", "prior_function", "posterior_function", "bvar_density",
    "bvar_forecast", "sbvar", "ms_estimation", "ms_simulation", "markov_switching", "svar",
    "model_comparison", "x13", "trend_component_model", "var_model", "pac_model", "var_expectation_model",
    "compilation_setup", "matched_moments", "native", "subsamples", "write_latex_dynamic_model"}
KEEP_STATEMENTS = {"planner_objective", "ramsey_model"}
KEEP_BLOCKS = {"model", "steady_state_model", "initval", "shocks", "ramsey_constraints"}
MATH = {"exp", "log", "log10", "sqrt", "abs", "max", "min", "sin", "cos", "tan", "atan", "normcdf", "normpdf"}
DROP_MODEL_OPTIONS = {"use_dll", "block", "bytecode", "mfs", "cutoff", "parallel_local_files",
                      "balanced_growth_test_tol"}


def model_id(path):
    return path[:-4].replace("/", "__")


def strip_block_comments(text):
    return re.sub(r"/\*.*?\*/", lambda m: "\n" * m.group(0).count("\n"), text, flags=re.S)


def strip_line_comment(line):
    """removes // and % comments outside quotes"""
    out = []
    q = None
    i = 0
    while i < len(line):
        c = line[i]
        if q:
            out.append(c)
            if c == q:
                q = None
        elif c == "$":
            q = c
            out.append(c)
        elif c in "'\"":
            # a quote after an identifier, a closing bracket or a quote is a MATLAB transpose
            prev = "".join(out).rstrip()[-1:] if out else ""
            if c == "'" and prev and (prev.isalnum() or prev in "_)]}'."):
                out.append(c)
            else:
                q = c
                out.append(c)
        elif c == "%" or line.startswith("//", i):
            break
        else:
            out.append(c)
        i += 1
    return "".join(out)


def find_semicolon(s):
    """index of the first ; outside quotes and brackets, or -1"""
    q = None
    depth = 0
    for i, c in enumerate(s):
        if q:
            if c == q:
                q = None
        elif c in "'\"$":
            # $...$: TeX names of declarations (may hold unbalanced brackets)
            q = c
        elif c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        elif c == ";" and depth <= 0:
            return i
    return -1


def split_statements(text):
    """[(kind, keyword, text)]: kind 'block', 'statement', 'assign' or 'native'"""
    lines = [strip_line_comment(l) for l in strip_block_comments(text).split("\n")]
    out = []
    i = 0
    params = set()
    while i < len(lines):
        line = lines[i]
        s = line.strip()
        if not s:
            i += 1
            continue
        m = re.match(r"([A-Za-z_][A-Za-z0-9_]*)", s)
        # Dynare keywords are case-insensitive (Faia 2008 writes PARAMETERS)
        word = m.group(1).lower() if m else ""
        if word in BLOCKS and re.match(r"%s\s*(\(.*\))?\s*;" % word, s, re.I):
            buf = [line]
            i += 1
            while i < len(lines) and not re.match(r"\s*end\s*;", lines[i]):
                buf.append(lines[i])
                i += 1
            if i < len(lines):
                buf.append(lines[i])
            i += 1
            out.append(("block", word, "\n".join(buf)))
            continue
        assign = re.match(r"([A-Za-z_][A-Za-z0-9_]*)\s*=(?!=)", s)
        if not (word in STATEMENTS or word in BLOCKS) and m:
            word = m.group(1)   # an identifier, not a keyword: keep its case
        if word in STATEMENTS or (assign and assign.group(1) in params):
            buf = line
            while find_semicolon(buf) < 0 and i + 1 < len(lines):
                i += 1
                buf += "\n" + lines[i]
            k = find_semicolon(buf)
            if k < 0:
                # no ; until the end of the file: take the rest as the statement
                k = len(buf) - 1
            stmt = buf[:k + 1]
            rest = buf[k + 1:]
            kind = "assign" if (assign and assign.group(1) in params and word not in STATEMENTS) else "statement"
            out.append((kind, word, stmt))
            if word == "parameters":
                body = re.sub(r"\$[^$]*\$|\([^)]*\)", " ", stmt[len("parameters"):-1])
                params.update(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", body))
            if rest.strip():
                lines[i] = rest
                continue
            i += 1
            continue
        out.append(("native", word, line))
        i += 1
    return out


def reduce(stmts):
    keep = []
    dropped = {}
    notes = []
    linear = False
    first_order = None
    has_stoch_simul = False
    cut = False
    has_varexo = False

    declared = {}      # name -> declaration keyword
    promoted = []      # inline MATLAB variables turned into parameters
    first_nondecl = None

    def drop(what):
        dropped[what] = dropped.get(what, 0) + 1

    # model-local variables (#name = ...) can't also be parameters
    local_names = set()
    for kind, word, text in stmts:
        if kind == "block" and word == "model":
            local_names.update(re.findall(r"#\s*([A-Za-z_][A-Za-z0-9_]*)\s*=", text))
    for kind, word, text in stmts:
        if kind == "native":
            # a one-line MATLAB assignment `x = <expression>;` of a new name, whose expression uses only
            # numbers, parameters, earlier such names and elementary functions, before the first computing
            # command: x becomes a parameter (same value in MATLAB and Dynare.jl), because later parameter
            # assignments or shocks blocks may use it (Andreasen 2012, Ascari and Sbordone 2014, Collard 2001)
            m = re.match(r"\s*([A-Za-z_][A-Za-z0-9_]*)\s*=(?!=)\s*([^;'\"\[\]{}]*);\s*$", text)
            if m and not cut and m.group(1) not in declared and m.group(1) not in local_names:
                rhs = re.sub(r"(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", " ", m.group(2))
                names = set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", rhs))
                known = {n for n, k in declared.items() if k == "parameters"} | set(promoted) | MATH
                if names <= known and m.group(2).strip():
                    if m.group(1) not in promoted:
                        promoted.append(m.group(1))
                    keep.append("%s = %s;" % (m.group(1), m.group(2).strip()))
                    if first_nondecl is None:
                        first_nondecl = len(keep) - 1
                    continue
            drop("inline MATLAB line")
            if "set_param_value" in text:
                notes.append("dropped inline MATLAB set_param_value: " + text.strip()[:120])
            continue
        if word == "stoch_simul" and not has_stoch_simul:
            has_stoch_simul = True
            m = re.search(r"\border\s*=\s*(\d+)", text)
            first_order = int(m.group(1)) if m else 2
        if word == "ramsey_policy" and not cut:
            opts = re.search(r"\((.*)\)", text, re.S)
            kept = []
            if opts:
                for o in re.findall(r"(planner_discount\s*=\s*[^,)]+|instruments\s*=\s*\([^)]*\))", opts.group(1)):
                    kept.append(o.strip())
            keep.append("ramsey_model(" + ", ".join(kept) + ");" if kept else "ramsey_model;")
            notes.append("ramsey_policy replaced by ramsey_model(%s) and stoch_simul" % ", ".join(kept))
            if not has_stoch_simul:
                has_stoch_simul = True
                m = re.search(r"\border\s*=\s*(\d+)", text)
                first_order = int(m.group(1)) if m else 1
        if word in CUT:
            if word == "discretionary_policy":
                notes.append("NOTCOMPARABLE discretionary_policy (missing in Dynare.jl)")
            cut = True
            drop(word)
            continue
        if cut:
            drop(word if kind != "assign" else "parameter assignment after the first computing command")
            continue
        if kind == "assign":
            keep.append(text.strip())
            if first_nondecl is None:
                first_nondecl = len(keep) - 1
            continue
        if kind == "block":
            if word not in KEEP_BLOCKS:
                drop(word + " block")
                continue
            if word == "shocks" and re.search(r"\bperiods\b", text):
                drop("shocks block with deterministic periods")
                continue
            if word == "model":
                head, body = text.split(";", 1)
                m = re.match(r"\s*model\s*\((.*)\)\s*$", head, re.S | re.I)
                if m:
                    opts = [o.strip() for o in m.group(1).split(",") if o.strip()]
                    linear = linear or "linear" in opts
                    kept = [o for o in opts if o.split("=")[0].strip() not in DROP_MODEL_OPTIONS]
                    for o in opts:
                        if o not in kept:
                            notes.append("model option dropped: " + o)
                    head = "model(" + ", ".join(kept) + ")" if kept else "model"
                text = head + ";" + body
            keep.append(text.strip())
            if first_nondecl is None:
                first_nondecl = len(keep) - 1
            continue
        if word in DECLARATIONS:
            if word == "varexo":
                has_varexo = True
            body = re.sub(r"\$[^$]*\$|\([^)]*\)", " ", text.strip()[len(word):-1])
            for n in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", body):
                declared.setdefault(n, word)
            keep.append(text.strip())
            continue
        if word in KEEP_STATEMENTS:
            keep.append(text.strip())
            continue
        drop(word)
    if promoted:
        at = first_nondecl if first_nondecl is not None else len(keep)
        keep.insert(at, "// inline MATLAB variables of the original file, declared as parameters by make_models.py\n"
                        "parameters " + " ".join(promoted) + ";")
        notes.append("inline MATLAB assignments kept as parameters: " + " ".join(promoted))
    return keep, dropped, notes, linear, first_order, has_stoch_simul, has_varexo


def main():
    if not os.path.exists(PREPROCESSOR):
        sys.exit("preprocessor not found: " + PREPROCESSOR)
    files = [l.strip() for l in open(LIST) if l.strip()]
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    rows = []
    for f in files:
        mid = model_id(f)
        folder, base = os.path.split(f)
        name = base[:-4]
        reason = ""
        tmp = tempfile.mkdtemp()
        try:
            shutil.copytree(os.path.join(SRC, folder), os.path.join(tmp, "m"))
            r = subprocess.run([PREPROCESSOR, base, "onlymacro", "savemacro=expanded.mod"],
                               cwd=os.path.join(tmp, "m"), capture_output=True, text=True)
            exp = os.path.join(tmp, "m", "expanded.mod")
            if not os.path.exists(exp):
                rows.append([mid, f, "no", "macro expansion failed: " + (r.stdout + r.stderr).strip()[-200:], "", "", ""])
                continue
            text = open(exp, encoding="utf-8", errors="replace").read()
        finally:
            shutil.rmtree(tmp)
        stmts = split_statements(text)
        keep, dropped, notes, linear, k0, has_ss, has_varexo = reduce(stmts)
        if os.path.exists(os.path.join(SRC, folder, name + "_steadystate.m")):
            reason = "external %s_steadystate.m (MATLAB code; Dynare.jl doesn't run it)" % name
        for n in sorted(set(notes)):
            if n.startswith("NOTCOMPARABLE"):
                reason = (reason + "; " if reason else "") + n[len("NOTCOMPARABLE "):]
        if not has_varexo:
            reason = (reason + "; " if reason else "") + "no varexo (no stoch_simul possible)"
        orders = {1}
        if k0 in (2, 3):
            orders.add(k0)
        if not linear:
            orders.update({2, 3})
        orders = sorted(orders)
        d = os.path.join(OUT, mid)
        os.makedirs(d)
        with open(os.path.join(d, "reduction.txt"), "w") as io:
            io.write("source: test/models/DSGE_mod/%s (macro-expanded by the Dynare 7.2 preprocessor)\n" % f)
            io.write("first stoch_simul order in the file: %s\n" % (k0 if has_ss else "none (no stoch_simul)"))
            io.write("model(linear): %s\n" % ("yes" if linear else "no"))
            io.write("comparable: %s\n" % ("no: " + reason if reason else "yes"))
            io.write("dropped:\n")
            for k in sorted(dropped):
                io.write("  %s: %d\n" % (k, dropped[k]))
            for n in notes:
                io.write("note: %s\n" % n)
        if not reason:
            with open(os.path.join(d, "common.inc"), "w") as io:
                io.write("// Reduced copy of test/models/DSGE_mod/%s, written by make_models.py; do not edit.\n" % f)
                io.write("// What was dropped: reduction.txt.\n\n")
                io.write("\n\n".join(keep) + "\n")
            for k in orders:
                with open(os.path.join(d, "o%d.mod" % k), "w") as io:
                    io.write("// written by make_models.py; do not edit\n@#include \"common.inc\"\n")
                    io.write("steady;\n")
                    io.write("stoch_simul(order=%d, irf=0, periods=0, nograph, nomoments, noprint);\n" % k)
        rows.append([mid, f, "no" if reason else "yes", reason, " ".join(str(k) for k in orders) if not reason else "",
                     k0 if has_ss else "", "yes" if linear else "no"])
    with open(os.path.join(HERE, "models.csv"), "w", newline="") as io:
        w = csv.writer(io)
        w.writerow(["id", "source", "comparable", "reason", "orders", "file_order", "linear"])
        w.writerows(rows)
    print("%d models, %d comparable" % (len(rows), sum(r[2] == "yes" for r in rows)))


if __name__ == "__main__":
    main()
