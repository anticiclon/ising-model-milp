# Ising Model Ground State Solver

Exact computation of ground states for Ising spin glass systems using Mixed Integer Linear Programming (MILP) and branch-and-cut optimization.

## Features

- **Two formulations**: Node-based and edge-based (max-cut)
- **Exact solutions**: Finds provably optimal ground states
- **Branch-and-cut**: Dynamic cycle inequality generation via Barahona-Mahjoub algorithm
- **Multiple graph types**: Grid, complete, hexagonal, Erdős-Rényi
- **Multiple coupling distributions**: Ferromagnetic, antiferromagnetic, ±1, Gaussian
- **Magnetic field support**: External field via ghost node method

## Requirements

- Python 3.8+
- Gurobi Optimizer 10.0+ (requires license)
- NetworkX
- NumPy

## Installation
```bash
# Clone the repository
git clone https://github.com/YOUR_USERNAME/ising-model-solver.git
cd ising-model-solver

# Install dependencies
pip install -r requirements.txt
```

## Usage
```python
from ising_solver import generate_ising_input, solve_edge_formulation

# Generate a 6-node complete graph with Gaussian couplings
G, h = generate_ising_input(graph_type='complete', size=6, 
                             weight_type='gaussian', h=0.0, seed=42)

# Solve using edge formulation (branch-and-cut)
energy, objective, runtime, cuts, iterations = solve_edge_formulation(G, h)

print(f"Ground state energy: {energy:.6f}")
print(f"Cuts added: {cuts}")
```

## Mathematical Background

This implementation is based on the paper:

**Liers, F., Jünger, M., Reinelt, G., & Rinaldi, G. (2004).** 
*Computing Exact Ground States of Hard Ising Spin Glass Problems by Branch-and-cut.* 
In New Optimization Algorithms in Physics (pp. 47-68). Wiley-VCH.

### Key Ideas

1. **Ising Model to Max-Cut transformation**: The ground state problem is equivalent to finding a maximum weighted cut
2. **Cycle Polytope relaxation**: LP relaxation using cycle inequalities
3. **Barahona-Mahjoub separation**: Polynomial-time algorithm for finding violated cycle inequalities
4. **Ghost node method**: Elegant handling of external magnetic field

## License

MIT License (or your preferred license)

## Citation

If you use this code in your research, please cite:
```bibtex
@software{ising_solver_2025,
  author = {Your Name},
  title = {Ising Model Ground State Solver},
  year = {2025},
  url = {https://github.com/YOUR_USERNAME/ising-model-solver}
}
```

## Acknowledgments

- Based on the work of Liers et al. (2004)
- Uses Gurobi optimization solver
