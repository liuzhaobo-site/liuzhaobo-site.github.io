"""Supplementary material for Appendix D.3 of
"Minimax Regret Rates for Adaptive LQG Control on Fixed Parameter Sets".

Install z3-solver for Python 3 and run: python3 verify_d3_energy.py
The three polynomial feasibility tests certify the gain intervals and endpoint
inequalities. The vertex checks print exact minima of the four leading
principal minors of H - M^T H M - I/100. All model data are rational.
"""
from fractions import Fraction as F
from itertools import product
from z3 import And, Or, RealVal, Reals, SolverFor, simplify, unsat

GAIN_BOX = ((".08", ".56"), (".41", ".64"), (".63", ".64"), (".01", ".11"))
STIFFNESS = (".5", "2")


def check_riccati(dual, endpoint_check=False):
    k, p, c, d = Reals("k p c d")
    h, damping = RealVal(".2"), RealVal(".7")
    # Columns of A (or of A^T in the dual problem) and the input direction.
    if dual:
        a, b, u = (1, h), (-h*k, damping), (1, 0)
    else:
        a, b, u = (1, -h*k), (h, damping), (0, h)

    def quadratic(v, w):
        return v[0]*(p*w[0]+c*w[1]) + v[1]*(c*w[0]+d*w[1])

    scale = 1 + quadratic(u, u)
    first, second = quadratic(u, a), quadratic(u, b)
    # Multiply the symmetric 2x2 Riccati equation by its positive denominator.
    residuals = ((p-1-quadratic(a, a))*scale + first**2,
                 (c-quadratic(a, b))*scale + first*second,
                 (d-1-quadratic(b, b))*scale + second**2)
    solver = SolverFor("QF_NRA")
    solver.add(k >= RealVal(".5"), k <= 2, p >= 1, d >= 1, p*d > c*c)
    solver.add(*(simplify(v, som=True) == 0 for v in residuals))
    if endpoint_check:
        solver.add(Or(And(k == RealVal(".5"), first <= RealVal(".53")*scale),
                      And(k == 2, first >= RealVal(".11")*scale)))
    else:
        # For the prediction covariance J=(p,c)^T/(1+p), before multiplication by A.
        nums = (p, c) if dual else (first, second)
        intervals = GAIN_BOX[2:] if dual else GAIN_BOX[:2]
        outside = [Or(v <= RealVal(lo)*scale, v >= RealVal(hi)*scale)
                   for v, (lo, hi) in zip(nums, intervals)]
        solver.add(Or(*outside))
    assert solver.check() == unsat, "the proposed Riccati bound was not certified"


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * a * determinant([r[:j]+r[j+1:] for r in matrix[1:]])
               for j, a in enumerate(matrix[0]))


def next_state(z, true_k, model_k, K1, K2, J1, J2):
    x1, x2, q1, q2 = z
    innovation = x1-q1
    a, b = q1+J1*innovation, q2+J2*innovation
    control = -K1*a-K2*b
    return (x1+x2/5, (control-true_k*x1)/5+F(7, 10)*x2,
            a+b/5, (control-model_k*a)/5+F(7, 10)*b)


def energy_pair(z, w):
    return (8*(z[0]*w[0]+(z[0]+z[1])*(w[0]+w[1])) + z[2]*w[2]
            + 3*(z[1]-z[3])*(w[1]-w[3]))


def vertex_minors(parameters):
    basis = [tuple(F(i == j) for i in range(4)) for j in range(4)]
    propagated = [next_state(e, *parameters) for e in basis]
    matrix = [[energy_pair(e, f)-energy_pair(propagated[i], propagated[j])-F(i == j, 100)
               for j, f in enumerate(basis)] for i, e in enumerate(basis)]
    return [determinant([r[:n] for r in matrix[:n]]) for n in range(1, 5)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks.")
    for dual, endpoints in ((False, False), (True, False), (False, True)):
        check_riccati(dual, endpoints)
    assert F(".53")*F(".63") > F(".33")
    assert F(".11")*F(".64")+F(".64")*F(".11") < F(".15")
    vertices = product(STIFFNESS, STIFFNESS, *GAIN_BOX)
    minima = list(map(min, zip(*(vertex_minors(tuple(map(F, v))) for v in vertices))))
    assert all(v > t for v, t in zip(minima, map(F, ("1.18", ".68", ".55", ".05"))))
    print("Both gain enclosures and endpoint inequalities certified.")
    print("Exact minima of the four leading principal minors at 64 vertices:")
    for value in minima:
        print(value, float(value))
