# Report Jacobi Solver

## Improvements observed in time

The matrix-free implementation (`solverJacobi2D_C`) achieves a **significant reduction in execution time** (~75% faster) compared to the COO-based `solverJacobi2D_A`. This improvement is due to:
- Elimination of sparse matrix data structure overhead
- Direct stencil-based updates on the 2D grid
- Better cache locality and reduced memory access latency

## Memory usage improvements

The matrix-free approach eliminates the storage of the coefficient matrix entirely, reducing memory footprint proportional to the number of non-zero entries (`nnz`). This is particularly beneficial for large grid sizes.

## Versatility

- Jacobi A: General-purpose – can solve any linear system provided in COO format.
- Jacobi C: Specialized – only applicable to the 5-point Laplace stencil on a structured 2D grid with Dirichlet boundary conditions.

The optimized version sacrifices generality for performance and memory efficiency, making it suitable only for specific problem types.

## Programmer demands

- Increased initial effort: Implementing a matrix-free solver requires deeper understanding of the PDE, discretization, and boundary conditions.
- Reduced debugging complexity: Fewer data structures mean fewer indexing errors.
- Simplified data flow: No need to assemble or store the matrix system.

This means higher upfront development cost, but more maintainable and efficient code for the target problem.

## Tolarance considerations and iterative mothod advantages

- Both provided iterative solvers converge to similar tolerances (`~1e-4`) with comparable iteration counts (`~31k`).
- The matrix-free version does not alter convergence behavior, preserving the numerical properties of the Jacobi method.
- Compared to direct solvers, iterative solvers allow early stopping based on the residual and the provided tolerance, providing flexibility between accuracy and computational cost. Since direct solvers compute the exact solution they may be much slower and memory inefficient (e.g. due to matrix decomposition, destroying sparsity pattern). Iterative solver therefore provide a better alternative with a slight trade off in precision. Furthermore, for iterative solvers the convergence behavior must be considered. In the case of the jacobi solver multi grid methods can increase convergence.

## Optimization flags

Aggressive optimization through compiler flags like -O3 or -ffast-math may reorder mathematical operations, s.t. they are computed faster. While the computations are mathematically equivalent, the reordering of floating point operations may lead to different results, especially in case of ill conditioned operations.
Since the maths is still correct, the solver will most probably still converge, however the convergence speed and the final result may be slightly different then expected if it was computed without and optimization flags.

