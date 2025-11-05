# Ising Model Ground State Solver

Exact computation of ground states for Ising spin glass systems using Mixed Integer Linear Programming (MILP) and branch-and-cut optimization.

## Features

- **Two formulations**: Node-based and edge-based (max-cut)
- **Exact solutions**: Finds provably optimal ground states
- **Branch-and-cut**: Dynamic cycle inequality generation via Barahona-Mahjoub algorithm
- **Multiple graph types**: Grid, complete, hexagonal, Erdős-Rényi
- **Multiple coupling distributions**: Ferromagnetic, antiferromagnetic, ±1, Gaussian
- **Magnetic field support**: External field via ghost node method

## Mathematical Background

This implementation is based on the paper:

**Liers, F., Jünger, M., Reinelt, G., & Rinaldi, G. (2004).** 
*Computing Exact Ground States of Hard Ising Spin Glass Problems by Branch-and-cut.* 
In New Optimization Algorithms in Physics (pp. 47-68). Wiley-VCH.

- Based on the work of Liers et al. (2004)
- Uses Gurobi optimization solver
