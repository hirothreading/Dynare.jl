# How far MATLAB's and Dynare.jl's nu and log densities of prior i8 (inverse gamma 1, mean 1, standard deviation
# 0.01) are from a 256-bit solution (README.md): julia --project=. test/parity/prior_bounds/check_nu_bigfloat.jl
using SpecialFunctions, Dynare
setprecision(256)
sg=0.01; σ2=big(sg*sg); μ2=big(1.0)
f(ν)=log(2μ2)-log((σ2+μ2)*(ν-2))+2*(loggamma(ν/2)-loggamma((ν-1)/2))
lo,hi=big(1000.0),big(20000.0)
while hi-lo>1e-40; m=(lo+hi)/2; f(m)>0 ? (global lo=m) : (global hi=m); end
ν=lo; s=(σ2+μ2)*(ν-2)
println("sign check ", f(big(1000.0)), " ", f(big(20000.0)))
lp(x,s,ν)=log(big(2))-loggamma(ν/2)-ν/2*(log(big(2))-log(s))-(ν+1)*log(x)-s/2/x^2
α,θ=Dynare.inverse_gamma_1_specification(1.0,sg*sg)
rows=[split(l,',') for l in eachline("test/parity/prior_bounds/fixtures_priors.csv") if occursin("\"i8\"",l)]
g(q)=parse(Float64,only(r[end] for r in rows if r[3]==q && r[2]==""))
println("nu big ",Float64(ν)," julia rel ",Float64(2α/ν-1)," matlab rel ",Float64(g("p7")/ν-1))
for r in rows; r[3]=="lpdf" || continue; x=parse(Float64,r[2]); x>0 || continue; m=parse(Float64,r[end]); j=Dynare.logpdf(Dynare.InverseGamma1(α,θ),x)
 t=lp(big(x),s,ν); println(x," true ",Float64(t)," matlab err ",Float64(m-t)," julia err ",Float64(j-t)); end
