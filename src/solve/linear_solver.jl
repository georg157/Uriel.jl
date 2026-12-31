# --------------------------------------------------------------------------------------
# Sparse direct solvers

# The sparse factorization behind every solve: (A, previous factorization or nothing) -> F
# with F \\ r. The previous one is reused for its symbolic analysis (A's pattern is fixed).
# `dense_block` tells that A holds one (the rim of a condensed problem), for the ordering.
_umfpack(A, F; dense_block = false) = F isa SparseArrays.UMFPACK.UmfpackLU ? lu!(F, A) : lu(A)
const _FACTORIZE = Ref{Any}(_umfpack)
# a fresh factorization with the selected backend (see set_linear_solver!)
_factor(A) = _FACTORIZE[](A, nothing)

# Pardiso factorizes the lower triangle as a complex-symmetric LDLᵀ (A = Aᵀ, see the physics invariants). Selecting it also
# sets BLAS to one thread: MKL's and OpenBLAS's threads otherwise compete for the same cores (measured 3× slower). On a 2D
# problem at 22 500 unknowns it factorizes 6× faster than UMFPACK on 4 threads; whole optimizations ran 3× faster.
"""
    set_linear_solver!(backend=:umfpack; threads=Sys.CPU_THREADS) -> backend

Selects the sparse direct solver for every factorization, until changed again. The package starts with `:pardiso` on one
thread, and with `:umfpack` where Pardiso does not exist. A call with no backend selects `:umfpack`, so it replaces that start.

- `backend`: `:pardiso` (MKL Pardiso, on x86-64 Linux and Windows only) or `:umfpack` (single-threaded, twice as slow).
- `threads`: number of threads for Pardiso. More help one large 3D run. For several runs at once, give each process one.
"""
function set_linear_solver!(backend::Symbol = :umfpack; threads::Integer = Sys.CPU_THREADS)
    _FACTORIZE[] = backend == :umfpack ? _umfpack : _factorizer(Val(backend), Int(threads))
    backend
end
_factorizer(::Val{B}, threads) where {B} = throw(ArgumentError("unknown linear solver :$B (use :umfpack or :pardiso)"))
