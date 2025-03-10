import numpy as np
from functools import lru_cache
from sympy.physics.wigner import wigner_d_small
from sympy import Integer, symbols, lambdify, pprint
from myQC.sym_calc_header import sv_dict2sv
from pair.VQE.config import cells_total
from functools import reduce
import array_to_latex as a2l
from .sv_proj import Statevector_Proj

int_n = 1000


def solid_angles(num):
    "return alpha, beta, gamma for the solid angle. Non-inclusive at 2pi, pi, 2pi"
    return (
        np.linspace(0, 2 * np.pi, num, endpoint=True),
        np.linspace(0, np.pi, num, endpoint=True),
        np.linspace(0, 2 * np.pi, num, endpoint=True),
    )


a, b, c = solid_angles(num=int_n)

da = a[1] - a[0]
db = b[1] - b[0]
dc = c[1] - c[0]


def r_y(b, ts=0):
    """2qubits Ry rotation operator. A 4x4 matrix.
    ts: the tensor product of the rotation operator, i.e., return $R_y(b) \otimes R_y(b)$ for ts=2
    """

    r = np.array(
        [
            [1, 0, 0, 0],
            [
                0,
                np.cos(b / 2),
                np.sin(b / 2),
                0,
            ],
            [
                0,
                -np.sin(b / 2),
                np.cos(b / 2),
                0,
            ],
            [0, 0, 0, 1],
        ]
    )
    if ts > 0:
        return reduce(np.kron, [r] * ts)
    return r


def r_z(a, ts=0):
    """2qubits Rz rotation operator. A 4x4 matrix.
    ts: the tensor product of the rotation operator, i.e., return $R_z(b) \otimes R_z(b)$ for ts=2
    """
    r = np.diag([1, np.exp(1j * a / 2), np.exp(-1j * a / 2), 1])
    if ts > 0:
        return reduce(np.kron, [r] * ts)
    return r


# wigner_D can be seperated into m-dependent and m-independent part
def wigner_D_m(m):
    "It return the alpha-dependent (or gamma-dependent) part of the conjugate of wigner D_{j,m} matrix. It's a function of alpha (or gamma). Checked only for m=1,0,-1."
    return lambda alpha: np.exp(-1j * m * alpha)




def wigner_D_j_sym(j, m):
    J = int(2 * j) / Integer(2)
    beta = symbols("beta", real=True)
    m = int(m + j)
    return wigner_d_small(J, beta)[m, m]


def wigner_D_j(j, m):
    beta = symbols("beta", real=True)
    return lambdify(beta, wigner_D_j_sym(j, m), "numpy")



np.set_printoptions(precision=3)


def mat2tex(A):
    return a2l.to_ltx(A, arraytype="bmatrix", print_out=False)

N = cells_total * 2  # particles number
# N = cells_total # particles number

swap_12 = reduce(
    np.kron,
    [
        np.eye(2),
        np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, -1]]),
        np.eye(2),
    ]
    * (N // 2),
)



@lru_cache()
def op_proj(j, m, iso=False, N=N):
    "Integrate the angular momentum (spin or isospin) projection operator. The grid points are given by solid_angles(). On default it gives spin projection. If iso=True, it gives isospin projection."
    # to reduce the computational cost, we do integrals on three angles seperately

    # integrate the 2qubit rotation operator
    # get variable seperated Wigner D matrix

    wz = wigner_D_m(m)
    wy = wigner_D_j(j, m)

    # print("The Wigner D matrix element used: ", )

    D_alpha = 0
    for alpha in a:
        D_alpha += wz(alpha) * r_z(alpha, ts=N)
        # D_alpha +=  r_z(alpha)
        # print(D_alpha)

    D_beta = 0
    for beta in b:
        D_beta += np.sin(beta) * wy(beta) * r_y(beta, ts=N)

    if da == dc:
        D_gamma = D_alpha
    else:
        D_gamma = 0
        for gamma in c:
            D_gamma += wz(gamma) * r_z(gamma, ts=N)

    inte = D_alpha @ D_beta @ D_gamma

    # print(wz(1.3), mat2tex(r_z(1.3, ts=2)))
    # print("D_alpha = ", mat2tex(D_alpha))
    # print("int alpha = ", mat2tex( D_alpha * da))

    # print("D_beta = ", mat2tex(D_beta))
    # print("int beta = ", mat2tex( D_beta * db))

    # print("R_abc= ", mat2tex(inte))
    # print("int P_abc = ", mat2tex( inte * da * db * dc ))
    # print("int P_abc with coeff = ", mat2tex( (2*j+1)/8/np.pi**2 *  inte * da * db * dc))

    DeltaOmega = (2 * j + 1) / 8 / np.pi**2 * da * db * dc

    # print( mat2tex(block))
    # print( mat2tex(DeltaOmega  * inte) )

    if iso:
        # print(DeltaOmega * inte)
        inte = swap_12 @ inte @ swap_12
    # with open("swap.tex", "w+") as f:
    #     # print( mat2tex( swap_12 ) )
    #     f.write( mat2tex( swap_12 ).replace(" 0.00", " 0   ") )
    #     f.write("\n")
    #     f.write( mat2tex( DeltaOmega * inte.real ).replace(" 0.00", " 0   ") )
    #     exit()
    return inte * DeltaOmega




class QuantumCircuit_Proj(Statevector_Proj):
    """Simulate the projection in a way close to what happening in real quantum circuits."""

    def __init__(self, sv=None, probs=None):
        """If probs is given, sv is ignored. And Statevector_Prob is degenerated as a Dict()"""

        super().__init__(sv=sv, probs=probs)

    # def P_N(self, N=None, N1=None, N2=None):
    #     if N:
    #         sv_dict = {
    #             key: val for key, val in self.sv_dict.items() if key.count("1") == N
    #         }
    #         print("norm = ", np.linalg.norm(sv_dict2sv(sv_dict)))
    #         # exit()
    #         for key, val in sv_dict.items():
    #             print(key, key.count("1"), N, key.count("1") == N)
    #             if key.count("1") == N:
    #                 print(key, val)
    #     elif N1 and N2:
    #         sv_dict = {
    #             key: val
    #             for key, val in self.sv_dict.items()
    #             if key[:4].count("1") == N1 and key[4:8].count("1") == N2
    #         }

    #         for key, val in self.sv_dict.items():
    #             print(key, key[:4].count("1"), key[4:8].count("1"))
    #             # if key[:4].count("1") == N1 and key[4:8].count("1") == N2:

    #         if len(sv_dict) == 0:
    #             # raise ValueError(f"No state with N1={N1} and N2={N2} found.")
    #             sv_dict = {
    #                 key: val for key, val in self.sv_dict.items() if key.count("1") == N
    #             }

    #     else:
    #         raise ValueError("N or N1 and N2 must be given.")
    #     if not sv_dict:
    #         # if not sv_dict, instead of returning a Null state, return a state with all zero to keep the information of state space size
    #         sv_dict = {list(self.sv_dict.keys())[0]: 0}

        # return self.__class__(sv_dict).normalize()

    def P_S(self, S=0, M=0):
        """Projection onto S, M eigen-subspace
        If S=0,  project onto S^2=0 subspace
        If S=1,  project onto S^2=2 subspace
        ...

        """
        return self.__class__(op_proj(S, M) @ self.sv.data).normalize()

    def P_T(self, T=0, M=0):
        """Projection onto T eigen-subspace
        If T=0,

        """
        # sv = op_proj(T, M, iso=True) @ self.sv.data
        # sv = sv / np.linalg.norm(sv)
        
        # return self.__class__(sv).normalize()

        return self.__class__(op_proj(T, M, iso=True) @ self.sv.data).normalize()


if __name__ == "__main__":
    import numpy as np

    # print(a,b,c)

    # print(wigner_d_small())
    # print(wigner_D_j(1,0)(b), np.cos(b))
    # print(r_z(0))
    # print(mat2tex(op_proj(1, 1, iso=True)))
    # print(a)
    # for i in a:
    #     print(mat2tex(r_z(i)))
    # exit()

    sv = np.random.rand(256)
    # op_proj(1, 0, iso=True)
    # op_proj(0, 0, iso=False)

    sv = sv / np.linalg.norm(sv)
    sv = QuantumCircuit_Proj(sv)
    # sv = sv.P_S(1,0).P_N(N1=2, N2=2)
    #
    # print(type(sv), sv)
    from myQC.sym_calc_header import mat2md_tab, sv_dict2sv

    from itertools import permutations as PA, product

    count = lambda stb: stb.count("1")
    bits_n = lambda bs: [bs[i] for i in (2, 3, 6, 7)]  #
    bits_p = lambda bs: [bs[i] for i in (0, 1, 4, 5)]
    count_n = lambda bs: bits_n(bs).count("1")
    count_p = lambda bs: bits_p(bs).count("1")

    block_ind = {"0000", "0011", "0101", "0110", "1001", "1010", "1100", "1111"}

    # TODO delete this (used for test on one block projection)
    # change cell_total to change N

    if N == 2:
        inds_str = {i: 1 for i in block_ind if count(i) == N}
        proj_N = np.diag(sv_dict2sv(inds_str))
        st_val = [
            (0, 0, 1, 0),
            (0, 0, 1, 1),
            (0, 0, 1, -1),
            (1, 0, 0, 0),
            (1, 1, 0, 0),
            (1, -1, 0, 0),
        ]
        # s, sm = 1,-1
        # t, tm = 0,0
        # lb = f"P_{{S={s}, M={sm}}}P_{{T={t}, M={tm}}}"
        # lb = f"P_{{S={s}, M={sm}}}P_{{T={t}, M={tm}}}P_{{N=2}}"
        # prj = op_proj(s, sm, iso=False) @ op_proj(t, tm, iso=True)
        # @ op_proj(0, 0, iso=True)
        # prj = r_z(1.3, ts=N) @ r_y(2, ts=N) @ r_z(1.7, ts=N)

        # with open("proj.tex", "w+") as f:
        #     f.write(
        #         mat2md_tab(
        #             label= lb,
        #             # mat=prj,
        #             mat=prj @ proj_N,
        #             zfill=4,
        #         )
        #     )
    if N == 4:
        inds_str = {"".join(i) for i in product(block_ind, block_ind)}
        inds_str = {i: 1 for i in inds_str if count(i) == N}
        proj_N = np.diag(sv_dict2sv(inds_str)).real
        st_val = [
        # (0, 0, 0, 0),
        # (1, 1, 1, 1),
        (0, 0, 1, 0),
        (0, 0, 1, 1),
        (0, 0, 1, -1),
        (1, 0, 0, 0),
        (1, 1, 0, 0),
        (1, -1, 0, 0),
        # (1, 0, 0, 0),
        # (0, 0, 1, 1),
        # (0, 0, 2, 0),
        # (0, 0, 2, 1),
        # (0, 0, 2, 2),
    ]

    for s, sm, t, tm in st_val:

        lb = f"P_{{S={s}, M={sm}}}P_{{T={t}, M={tm}}}"
        lb = f"P_{{S={s}, M={sm}}}P_{{T={t}, M={tm}}}P_{{N={N}}}"
        prj = op_proj(s, sm, iso=False) @ op_proj(t, tm, iso=True)
        # @ op_proj(0, 0, iso=True)
        # prj = r_z(1.3, ts=N) @ r_y(2, ts=N) @ r_z(1.7, ts=N)
        preamble = (
            r"""\documentclass[preview, border=5pt]{standalone}
\usepackage{rotating}
% \usepackage[showframe]{geometry}
\usepackage{tikz}
\usepackage{physics}
\tikzset{
shortlinecont/.style={circle,line, minimum size=3pt},
}

\usepackage{booktabs, threeparttable}

\usepackage{caption}

\usepackage{blindtext}

\begin{document}
\captionsetup{width = 6cm}


\begin{threeparttable}
$\expval{"""
            + lb
            + r"""}$\; The first column specifies the position (\verb|row|, \verb|col|) of non-zero matrix elements. \verb|col| is omitted for diagonal elements. 
\\
\begin{tabular}{l|r}
  \toprule"""
        )

        after = r"""\bottomrule
\end{tabular}
\end{threeparttable}
\end{document} """

        with open("proj.tex", "w+") as f:
            f.write(preamble)
            f.write(
                mat2md_tab(
                    label=lb,
                    # mat=prj,
                    mat=prj.real @ proj_N,
                    zfill=cells_total * 4,
                    style="tex",
                )
            )
            f.write(after)

        from subprocess import run
        import os

        target_folder = (
            r"C:\Users\zhang\Documents\WorkDir\Tex\git\pairingTex\standalone"
        )
        cmd = "pdflatex -interaction=nonstopmode -output-directory=tex proj.tex"
        print(cmd)
        output = run(cmd)
        if output.returncode == 0:
            pdf = rf"S{s}{sm}_T{t}{tm}_N{N}.pdf"
            os.replace("./tex/proj.pdf", os.path.join(target_folder, pdf))

    # print( mat2md_tab (mat= prj @ 4))
