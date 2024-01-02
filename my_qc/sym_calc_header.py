import sympy as sym
from sympy import (
    sin,
    cos,
    pi,
    exp,
    sqrt,
    latex,
    Matrix,
    matrices,
    trigsimp,
    init_printing,
)
from sympy import Matrix as mat

init_printing(use_latex="mathjax")
import numpy as np

from qiskit import QuantumRegister, ClassicalRegister, QuantumCircuit
from qiskit.visualization import array_to_latex as atl

# == symbolic calculation
ii = sym.eye(2)
# For your own good, use expand first.
# It's super slow if there is only sym.simplify.
simp = lambda x: sym.simplify(sym.expand(x))


## == jupyter output
from IPython.display import display, Math, Markdown
from pytket.extensions.qiskit import qiskit_to_tk
from pytket.utils.symbolic import circuit_to_symbolic_unitary


def sym_rnd(sym_exp, percision):
    "percision is a integer indicating the digits to be rounded."
    _sym_exp = sym_exp
    for a in sym.preorder_traversal(_sym_exp):
        if isinstance(a, sym.Float):
            _sym_exp = _sym_exp.subs(a, round(a, percision))
    return _sym_exp


def qc2tex(_qc, simplify=True, rnd=True, precision=5):
    """
    convert quantumCircuit to latex string
    simplify (bool): simplify the matrix with sympy.simp if true
     precision (int): round the elements to certain digits if valid (default 5)
    """
    sym_mat = circuit_to_symbolic_unitary(qiskit_to_tk(_qc))

    if simplify:
        sym_mat = simp(sym_mat)
        sym_mat = trigsimp(sym_mat)

    if rnd:
        for a in sym.preorder_traversal(sym_mat):
            if isinstance(a, sym.Float):
                sym_mat = sym_mat.subs(a, round(a, precision))

    return sym_mat._repr_latex_()


def lprint(latex_string):
    "render of latex string"
    display(Math(latex_string))


def display_latex(obj_with_repr_latex):
    lprint(obj_with_repr_latex._repr_latex_())


# pretty printer for matrix of circuits
def qprint(_qc, simplify=True, rnd=True):
    "pretty print of qc matrix"
    lprint(qc2tex(_qc, simplify=simplify, rnd=rnd))


def mprint(md):
    display(Markdown(md))


import array_to_latex as a2l
mat2tex = lambda A: a2l.to_ltx(A, frmt="{:d}", arraytype="bmatrix", print_out=False)


import re


def quantikz_print(qc):
    t = qc.draw(output="latex_source")
    # print(t)
    spacing = "[row sep = 0.1cm, column sep=0.2cm]"
    t = re.sub(
        r".*\\Qcircuit @C=1.0em @R=0.2em @!R {",
        r"\\begin{tikzcd}" + spacing,
        t,
        flags=re.S,
    )
    t = re.sub(r"\\\\ }}\s*\\end{document}", r"\\end{tikzcd}", t)
    t = re.sub(r"\\targ", r"\\targ{}", t)
    t = re.sub(r"\\control", r"\\ctrl{}", t)
    t = re.sub(r"\\meter", r"\\meter{}", t)
    t = re.sub(r"\\measureD", r"\\measureD{}", t)
    t = re.sub(r"\\nghost.*?&", "", t)
    t = re.sub(
        r"\\lstick{/_{_{(\d*)}}}", r"\\qwbundle{\1}", t
    )  # measurement: number of wire bundles
    t = re.sub(r"\\lstick.*?&", r"\\lstick{} &", t)
    t = re.sub(r"\\,", "", t)  # clean spacing \,
    t = re.sub(r"\\mathrm", "", t)  # clean \mathrm
    # t = re.sub(r'\\multigate{(\d*)}{(.*)}', r'\\gate[wires=\1][1.7cm]{\2}', t)   # multi-qubit gate: declaration
    multi_gates = (
        lambda m: rf"\gate[wires={int(m.group(1))+1}][1.7cm]{{{m.group(2)}}}"
    )  # multi-qubit gate: declaration (make gate wires number + 1 )
    t = re.sub(
        r"\\multigate{(\d*)}{(.*)}", multi_gates, t
    )  # multi-qubit gate: declaration
    t = re.sub(r"\\ghost{.*}(?=_<<<)", "", t)  # clean \ghost gates
    t = re.sub(r"_<<<{(.*)}", r"\\gateinput[1]{\1}", t)  # multi-qubit gate: input label
    t = re.sub(r"\\dstick{.*?} \\cw \\ar @{<=} \[(.*?),0\]", r"\\cwbend{\1}", t)
    print(t)

    return t


# == encoding
from encodes_convert import *


def vec2bit(vec, rnd=False, skip_null=True):
    """Convert bitstring in standard binary encoding to a vector in standard binary basis
    [0,0,0,1] -> {'11':1}

    maybe we should make
    [0,1/2,0,1/4] -> {'01':1/2, '11':1/4}

    but right now we don't need to bother
    """
    num_qubits = int(np.log2(len(vec)))

    int2bit = "{0:0" + f"{num_qubits}b}}"
    # it gives a format string like {0:08b}

    _vec = np.round(vec, decimals=4) if rnd else np.array(vec)
    if skip_null:
        sv_dict = {int2bit.format(i): _vec[i] for i in _vec.nonzero()[0]}
    else:
        sv_dict = {int2bit.format(i): _vec[i] for i in _vec}

    return sv_dict


# == qc run helper
from qiskit import Aer, execute


def get_resulted_sv(qc):
    backend = Aer.get_backend("qasm_simulator")

    res = execute(
        qc,
        backend,
    ).result()

    return res.get_statevector()


def get_final_sv(qc):
    qc.save_statevector()

    return get_resulted_sv(qc)


gqsv = get_resulted_sv
gfsv = get_final_sv
### Define angles

from qiskit.circuit import Parameter, ParameterVector

the = ParameterVector("t", 7)

# the = Parameter("t")
eta = Parameter("n")
# the = [np.pi/4]*7

sv2std = vec2bit


def sv_dcit2prob(sv: dict, rnd=None, skip_null=True):
    """get normalized probobility distribution from statevector (amplitude)."""
    # PERF: replace np.linalg.norm
    keys = list(sv.keys())
    svs = np.array(list(sv.values()))

    svs = sv2prob(svs)
    if rnd:
        svs = np.around(svs, rnd)

    if skip_null:
        return {k: sv for k, sv in zip(keys, svs) if sv}

    return {k: sv for k, sv in zip(keys, svs)}


def sv2prob(sv, rnd=None):
    """get normalized probobility distribution from statevector (amplitude)."""
    # if not isinstance(sv, np.array):
    sv = np.array(sv)

    if any(sv.conj()):
        prob = sv * sv.conj()
    else:
        # when sv is an array of real values.
        # sv.conj() == [Nan, ...]
        print("sv is real")
        return sv
        # TODO raise error instead of returning sv

    # norm = sum(prob) if renorm else 1
    if rnd:
        np.around(prob, rnd)

    return prob.real


def sv2tex(sv, rnd=0, col = 3, skip_null=True, env="gather*"):
    """ convert statevector to latex string.
    Input:
        sv(dict or qiskit.StateVector): statevector
        rnd(int): digits to be rounded
        col(int): number of basis in one line
        skip_null(bool): skip null amplitude

    Output:
        latex string of statevector
    """
    if isinstance(sv, dict):
        output = ""
        i = 0

        rnder = f"{{:.{rnd}f}}" if rnd else "{:.5f}"
        # REFA separate the rounding and formatting
        for ind, amp in sv.items():
            if skip_null and rnd and abs(amp.real) < 1 / 10**rnd:
                continue

            if amp > 0:
                output += "+"
            output += rnder.format(amp.real) + f"\ket{{{ind}}}"
            if (i + 1) % col == 0:
                output += " \\\\\n"
                if "align" in env :
                    output += "&"
            i += 1
        if output.startswith("+"):
            output = output[1:]
        if "align" in env:
            output = "&" + output 
        if env:
            output = f"\\begin{{{env}}}\n" + output + f"\n\\end{{{env}}}"
        return output
    else:
        # if isinstance(sv, list) or isinstance(sv, np.ndarray)  :
        # if sv is an array, convert into std dict and call again.
        return sv2tex(sv2std(sv), rnd=rnd, col=col, skip_null=skip_null, env=env)
    raise Exception(f"Wrong var type {type(sv)}.")

def mat2stb(mat):
    'y,x indexes (in stb) of non-zero elements'
    indices_non_nuls = np.nonzero(mat)
    return [f"{x:04b} <- {y:04b}| {mat[x,y]}" for x,y in list(zip(indices_non_nuls[0], indices_non_nuls[1]))]

# alias

qc2tikz = quantikz_print

if __name__ == "__main__":
    # TODO add unit test
    pass