# Cantilever Beam: Optimal Depth Profile

Python optimization of the depth profile of a tip-loaded cantilever beam at fixed volume, using a cubic-spline parameterization and SLSQP.

## Problem
A 1000 mm long, 20 mm wide aluminium beam (E = 70 GPa) is fixed at the wall and carries a 1000 N load at the free tip. The depth h(x) is free to vary along the beam, measured from the tip (x = 0) to the wall (x = L).

- Design variables: depth at 8 equally spaced points, joined by a cubic spline
- Objective: minimize strain energy U = integral of M^2 / (2EI) dx with M = P x and I = b h^3 / 12
- Constraints: volume no greater than 1,100,000 mm3 (a straight 10 to 100 mm taper), spline depth always positive, each depth between 10 and 100 mm
- Solver: SciPy SLSQP, energy scaled by its starting value

## Result
| Design | Strain energy (N.mm) |
|---|---|
| Uniform 55 mm | 8,586 |
| Straight taper 10 to 100 mm | 5,865 |
| Optimized spline | 5,103 |

All three use the same volume. The optimized beam has 41% lower strain energy than the uniform beam and 13% lower than the straight taper. Optimal depths (mm), from the tip to the wall: 10.0, 30.9, 44.2, 53.8, 62.3, 69.6, 76.3, 82.3.

## Check against theory
For a tip load at fixed volume, the optimum satisfies h proportional to the square root of x. Matching the volume gives h(L) = 82.5 mm and U about 5,090 N.mm. The numerical optimum (82.3 mm at the wall, 5,103 N.mm) is within 0.3% of this. The depth at the tip stays at the 10 mm lower bound, because the theoretical depth goes to zero there.

## Run
```
pip install -r requirements.txt
python cantilever_beam_depth_optimization.py
```
The script prints the energies and depths and plots the optimized side view and the depth profile against the uniform and tapered designs.

## Files
- `cantilever_beam_depth_optimization.py`: spline model, optimizer and plots
- `requirements.txt`: packages needed
