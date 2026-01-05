# Report Jacobi Solver

## Improvements observed in time

The matrix-free implementation (`solverJacobi2D_C`) achieves a **significant reduction in execution time** (~75% faster) compared to the COO-based `solverJacobi2D_A`. This improvement is due to:
- Elimination of sparse matrix data structure overhead
- Direct stencil-based updates on the 2D grid
- Better cache locality and reduced memory access latency

## Memory usage improvements

The matrix-free approach **eliminates the storage of the coefficient matrix entirely**, reducing memory footprint proportional to the number of non-zero entries (`nnz`). This is particularly beneficial for large grid sizes.

## Impact on function versatility

- **Jacobi A**: General-purpose – can solve any linear system provided in COO format.
- **Jacobi C**: Specialized – only applicable to the 5-point Laplace stencil on a structured 2D grid with Dirichlet boundary conditions.

**Consequence**: The optimized version sacrifices generality for performance and memory efficiency, making it suitable only for specific problem types.

## Programmer demands and implementation complexity

- **Increased initial effort**: Implementing a matrix-free solver requires deeper understanding of the PDE, discretization, and boundary conditions.
- **Reduced debugging complexity**: Fewer data structures mean fewer indexing errors.
- **Simplified data flow**: No need to assemble or store the matrix system.

**Trade-off**: Higher upfront development cost, but more maintainable and efficient code for the target problem.

## Tolarance considerations and iterative mothod advantages

- Both solvers converge to similar tolerances (`~1e-4`) with comparable iteration counts (`~31k`).
- **Advantage of iterative methods**: Allow early stopping based on `TOL`, providing flexibility between accuracy and computational cost.
- The matrix-free version does not alter convergence behavior, preserving the numerical properties of the Jacobi method.

