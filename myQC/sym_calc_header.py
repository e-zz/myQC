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
    Convert QuantumCircuit to LaTeX string.

    Args:
        _qc (QuantumCircuit): The QuantumCircuit object to be converted.
        simplify (bool): Simplify the matrix with sympy.simp if True. Default is True.
        rnd (bool): Round the elements to a certain number of digits if True. Default is True.
        precision (int): The number of digits to round to. Default is 5.

    Returns:
        str: The LaTeX string representation of the QuantumCircuit.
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
    """
    Render LaTeX string.

    Args:
        latex_string (str): The LaTeX string to be rendered.
    """
    display(Math(latex_string))


def display_latex(obj_with_repr_latex):
    """
    Display LaTeX object.

    Args:
        obj_with_repr_latex: The object with a _repr_latex_ method.
    """
    lprint(obj_with_repr_latex._repr_latex_())


# pretty printer for matrix of circuits
def qprint(_qc, simplify=True, rnd=True):
    """
    Pretty print of QuantumCircuit matrix.

    Args:
        _qc (QuantumCircuit): The QuantumCircuit object to be printed.
        simplify (bool): Simplify the matrix with sympy.simp if True. Default is True.
        rnd (bool): Round the elements to a certain number of digits if True. Default is True.
    """
    lprint(qc2tex(_qc, simplify=simplify, rnd=rnd))


def mprint(md):
    """
    Display Markdown.

    Args:
        md (str): The Markdown string to be displayed.
    """
    display(Markdown(md))




import re


def quantikz_print(qc):
    """
    Print QuantumCircuit in quantikz format.

    Args:
        qc (QuantumCircuit): The QuantumCircuit object to be printed.

    Returns:
        str: The quantikz format string representation of the QuantumCircuit.
    """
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
from .encodes_convert import *


def vec2bit(vec, rnd=False, skip_null=True):
    """
    Convert bitstring in standard binary encoding to a vector in standard binary basis.
    [0,0,0,1] -> {'11':1}

    maybe we should make
    [0,1/2,0,1/4] -> {'01':1/2, '11':1/4}

    Args:
        vec (list or np.ndarray): The bitstring in standard binary encoding.
        rnd (bool): Round the elements to a certain number of digits if True. Default is False.
        skip_null (bool): Skip null amplitudes if True. Default is True.

    Returns:
        dict: The vector in standard binary basis.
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
    """
    Get the resulted statevector from executing a QuantumCircuit.

    Args:
        qc (QuantumCircuit): The QuantumCircuit object to be executed.

    Returns:
        np.ndarray: The resulted statevector.
    """
    backend = Aer.get_backend("qasm_simulator")

    res = execute(
        qc,
        backend,
    ).result()

    return res.get_statevector()


def get_final_sv(qc):
    """
    Get the final statevector from executing a QuantumCircuit.

    Args:
        qc (QuantumCircuit): The QuantumCircuit object to be executed.

    Returns:
        np.ndarray: The final statevector.
    """
    qc.save_statevector()

    return get_resulted_sv(qc)


### Define angles

from qiskit.circuit import Parameter, ParameterVector

the = ParameterVector("t", 7)

# the = Parameter("t")
eta = Parameter("n")
# the = [np.pi/4]*7



def sv_dcit2prob(sv: dict, rnd=None, skip_null=True):
    """
    Get the normalized probability distribution from a statevector.

    Args:
        sv (dict): The statevector.
        rnd (int): The number of digits to round to. Default is None.
        skip_null (bool): Skip null amplitudes if True. Default is True.

    Returns:
        dict: The normalized probability distribution.
    """
    keys = list(sv.keys())
    svs = np.array(list(sv.values()))

    svs = sv2prob(svs)
    if rnd:
        svs = np.around(svs, rnd)

    if skip_null:
        return {k: sv for k, sv in zip(keys, svs) if sv}

    return {k: sv for k, sv in zip(keys, svs)}

def sv2prob(sv, rnd=None):
    """
    Get the normalized probability distribution from a statevector.

    Args:
        sv (np.ndarray): The statevector.
        rnd (int): The number of digits to round to. Default is None.

    Returns:
        np.ndarray: The normalized probability distribution.
    """
    sv = np.array(sv)
    
    sv_type = sv.dtype


    if np.issubdtype(sv_type , np.complexfloating):
        prob = sv * sv.conj()
        if rnd:
            np.around(prob, rnd)
        prob = prob.real
    elif np.issubdtype(sv_type , np.floating):
        # when sv is an array of real values.
        # sv.conj() == [Nan, ...]
        prob = sv**2
        
    else: 
        raise Exception("sv: Wrong var type.", sv, sv_type)

    if rnd:
        prob = np.around(prob, rnd)
    return prob



tex_ket = lambda x: f"\\ket{{{x}}}"
def sv2tex(sv, rnd=0, col = 3, skip_null=True, env="gather*"):
    """
    Convert statevector to LaTeX string.

    Args:
        sv (dict or np.ndarray): The statevector.
        rnd (int): The number of digits to round to. Default is 0.
        col (int): The number of basis in one line. Default is 3.
        skip_null (bool): Skip null amplitudes if True. Default is True.
        env (str): The LaTeX environment to be used. Default is "gather*".

    Returns:
        str: The LaTeX string representation of the statevector.
    """
    if isinstance(sv, dict):
        output = ""
        i = 0

        rnder = f"{{:0.{rnd}f}}" if rnd else "{:+.5f}"
        rnder = "{:0." + f"{rnd}f}}" if rnd else "{:0.5f}"
        rnder += "{:+." + f"{rnd}f}}" if rnd else "{:0.5f}"
        rnder += "i"
        is_null = lambda x: rnd and abs(np.linalg.norm(x)) < 1 / 10**rnd
        for ind, amp in sv.items():
            if skip_null and is_null(amp):
                continue

            # if amp > 0:
            # sign = "+" if amp.real > 0 else "-"
            output += "+"
            output += "(" + rnder.format(amp.real, amp.imag) + ")"
            output += tex_ket(ind)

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
    raise Exception(f"sv: Wrong var type {type(sv)}.")

def  latex_braket(x,y, op, style = "md"):
    if style == "md":
        # return f"\\Braket{{{x}|{op}|{y}}}"
        if x == y:
            return f"{x}"
        else:
            return f"{x}\leftarrow {y}"
    elif style == "tex":
        # return f"\\mel{{{x}}}{{{op}}}{{{y}}}"
        if x == y:
            return f"{x}"
        else:
            return f"{x}, {y}"
        # return f"\\mel{{{x}}}{{{op}}}{{{y}}}"

def int2bin(i, zfill=4):
    bi = bin(i)[2:]
    padded_binary = bi.zfill(zfill)
    return padded_binary

def mat2md_tab_row(mat, use_latex = False, op ="\cdot", zfill = 4,  style = "md"):
    'y,x indexes (in stb) of non-zero elements'
    indices_non_nuls = np.nonzero(mat)
    
    #  if not use_latex:
    #   return [f"{x:04b} <- {y:04b}| {mat[x,y]}" for x,y in list(zip(indices_non_nuls[0], indices_non_nuls[1]))]

    # TODO allow op to be customized
    if style == "md":
        return [f"${latex_braket(f'{int2bin(x,zfill=zfill)}' ,f'{int2bin(y,zfill=zfill)}', style='md', op=op)}$ | {mat[x,y]}" for x,y in list(zip(indices_non_nuls[0], indices_non_nuls[1]))]
    elif style == "tex":
        return [f"${latex_braket(f'{int2bin(x,zfill=zfill)}' ,f'{int2bin(y,zfill=zfill)}', style='tex', op=op)}$ & {mat[x,y]}" for x,y in list(zip(indices_non_nuls[0], indices_non_nuls[1]))]

def  mat2md_tab(label="mat", title_row= None, mat=None, zfill=8, rnd =3, style="md"):
    """
    zfill: number of bits in the binary representation of the index.
    rnd: number of digits to round to.
    style: md or tex.
    """
    if style == "md":
        res = f'''||$\expval{{{label}}}$|\n|---|--:|\n'''
        res +=  "|" + '|\n|'.join(mat2md_tab_row(np.round(mat , rnd), style=style, zfill=zfill, op=label) ) + "|"
    elif style=="tex":
        # NOTE: label will be used as op
        res = ''
        # res += f'''& $\expval{{{label}}}$ \\\\ \hline \n'''
        res += '\\\\ \n'.join(mat2md_tab_row(np.round(mat , rnd), style=style, zfill = zfill, op=label))
        res += "\\\\ \n"
    return res

def mat2stb(mat):
    'y,x indexes (in stb) of non-zero elements'
    indices_non_nuls = np.nonzero(mat)
    return [f"{x:04b} <- {y:04b}| {mat[x,y]}" for x,y in list(zip(indices_non_nuls[0], indices_non_nuls[1]))]

def check_commutativity(A, B, threshold=1e-10):
    commutator = A @ B - B @ A
    non_zero_positions = np.nonzero(np.abs(commutator) > threshold)
    return non_zero_positions[0].size == 0, non_zero_positions

# alias

import array_to_latex as a2l
mat2tex = lambda A: a2l.to_ltx(A, frmt="{:d}", arraytype="bmatrix", print_out=False)
sv2std = vec2bit
gqsv = get_resulted_sv
gfsv = get_final_sv
qc2tikz = quantikz_print

if __name__ == "__main__":
    # TODO add unit test
    pass