# Installation and configuration

## Software requirements
Dynare is available for all plateforms supported by the current
stable version of Julia
(https://julialang.org/downloads/#supported_platforms). It should also
work with older versions of Julia starting with version 1.10.

## Installation of Dynare

In Julia, install the Dynare.jl package:
```
using Pkg
pkg"add Dynare"
```

## Using Dynare
In order to start using Dynare in Julia, type
```
using Dynare
```

## Optional extensions

### Pardiso
If you want the solution of very large perfect foresight models and
reduce the memory consumption, use the Pardiso package
(https://github.com/JuliaSparse/Pardiso.jl) and type

```
pkg"add Pardiso"
using Pardiso
```

Dynare.jl uses MKL Pardiso, which needs MKL. MKL is not available on Apple silicon, and
recent MKL_jll versions only support x86_64 Linux and Windows. Where MKL is missing, loading
Pardiso still works, but asking for the Pardiso linear solver raises an error.

### PATHSolver
If you want to solve perfect foresight models with occasionally
binding constraints use the PATHSolver package
(https://github.com/chkwon/PATHSolver.jl) and type
```
pkg"add PATHSolver"
using PATHSolver
```

