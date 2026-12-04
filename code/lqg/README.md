# Stability certificate for fixed-set adaptive LQG control

Verification script for Appendix D.3 of **Minimax Regret Rates for Adaptive LQG Control on Fixed Parameter Sets**, by Zhaobo Liu.

The script checks the Riccati gain intervals and endpoint inequalities using Z3's exact real arithmetic, and checks the leading principal minors at all 64 vertices using rational arithmetic. It requires no manuscript files or simulation data.

## Run

Requirements: Python 3 and `z3-solver`.

```sh
python3 -m pip install z3-solver
python3 verify_d3_energy.py
```

Run without Python's `-O` option. The polynomial feasibility checks may take several minutes.

Successful completion prints:

```text
Both gain enclosures and endpoint inequalities certified.
Exact minima of the four leading principal minors at 64 vertices:
743449007/625000000 1.1895184112
8588237843/12500000000 0.68705902744
1719158850651/3125000000000 0.55013083220832
4008509200111/78125000000000 0.0513089177614208
```
