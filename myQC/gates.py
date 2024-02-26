import sympy as sym
from sympy import (sin,cos,
pi,
exp,
sqrt,
latex,
Matrix,
matrices,
init_printing, tensorproduct)
from sympy import Matrix 
mat = Matrix
init_printing(
    use_latex='mathjax'
)
from sympy.physics.quantum import TensorProduct as tp

# For your own good, use expand first.
# It's super slow if there is only sym.simplify.

def simp(x):
    return sym.simplify(sym.expand(x,tensorproduct=True))
    
def sim_eval(x):
    "simplify and evaluate the expression. Return a float."
    return sym.simplify(x).evalf()

theta = sym.symbols('theta',real=True)
eta = sym.symbols('eta',real=True)

im = sym.I
def e(x): return cos(x)-im*sin(x)
# exp(-im*x) 


g1 = sym.eye(2)
x = mat([
    [0, 1],
    [1, 0]
])
y = mat([
    [0, -im],
    [im, 0]
])
z = mat([
    [1, 0],
    [0, -1]
])

Qp = (x - im * y)/2
Qm = (x + im * y)/2

s = sin(theta/2)
c = cos(theta/2)
se = sin(eta/2)
ce = cos(eta/2)
rx = mat([[c, -im*s],
          [-im*s, c]])
ry = mat([[c, -s],
          [s, c]])
rz = mat([[e(-theta/2), 0],
          [0, e(theta/2)]])
rzd = rz.subs(theta,-theta)

gamma = rx.subs(theta,pi/2)
gammat = gamma.conjugate()
rzt = rz.conjugate()

gh = 1/sqrt(2)*mat(
    [[1, 1],
     [1, -1]]
)
hstack = matrices.common.MatrixCommon.hstack
vstack = matrices.common.MatrixCommon.vstack
zeros = sym.zeros(2)


def Ctrl(gate): return vstack(hstack(g1, zeros),
                              hstack(zeros, gate))


crx = Ctrl(rx)
cry = Ctrl(ry)
crz = Ctrl(rz)

cx = Ctrl(x)
cy = Ctrl(y)
cz = Ctrl(z)

swap = sym.Matrix(
    [[1, 0, 0, 0],
     [0, 0, 1, 0],
     [0, 1, 0, 0],
     [0, 0, 0, 1]])

# tx = tp(g1,x)
tx = sym.Matrix(
    [[0, 1, 0, 0],
     [1, 0, 0, 0],
     [0, 0, 0, 1],
     [0, 0, 1, 0]])
# import qiskit.aqua.operators


def Givens(qc,theta, r=None,n=None):
    'Givens rotation'
    # another way to implement this is 
        # qc.append(sqrt_iSWAP, [0,1])
        # qc.rz(-1*the2, 0)
        # qc.rz(np.pi+the2, 1)
        # qc.append(sqrt_iSWAP, [0,1])
        # # siswap(qc)
        # qc.rz(np.pi, 1)
    # see  sym_iswap.ipynb
    # TODO support arg r
    if r:
        reg = r
    elif n:
        reg = qc.qregs
    else:
        raise 'invalid registers for Givens rotation gate.'
    q0, q1 = n 
    qc.s(q0)
    qc.s(q1)
    qc.h(q1)
    qc.cnot(q1,q0)
    qc.ry(-1*theta,q0)
    qc.ry(-1*theta,q1)
    qc.cnot(q1,q0)
    qc.h(q1)
    qc.sdg(q0)
    qc.sdg(q1)
    return qc