# %%
from functools import lru_cache

def get_right_starting_1010(N):
    return int("0101"[:N%4][::-1] + "1010" * (N//4), 2)

def get_right_starting_0101(N):
    return int("1010"[:N%4][::-1] + "0101" * (N//4), 2)



import numpy as np

def count(binary_str, position_type=None):
    bits = np.array(list(map(int, binary_str)))

    N = np.sum(bits[::4]) + np.sum(bits[1::4])  # Sum of bits at even indices
    P = np.sum(bits[2::4]) + np.sum(bits[3::4])  # Sum of bits at odd indices

    if position_type == 'N':
        return N
    elif position_type == 'P':
        return P
    else:
        return N, P

def count_N(binary_str, num_qubits=None):
    num_qubits = num_qubits or len(binary_str)
    return count(format(i, f'0{num_qubits}b'), 'N')

def count_P(binary_str, num_qubits=None):
    num_qubits = num_qubits or len(binary_str)
    return count(format(i, f'0{num_qubits}b'), 'P')

# @lru_cache()
def n_counting_matrix_diag(N):
    "Nn and Np operator in matrix form but only the diagonal ones."
    # from myQC.sv import count
    
    NP =  np.array([count(format(i, f'0{N}b')) for i in range(2**N)])

    # return N and P seperately in shape 1xn
    return NP[:, 0], NP[:, 1]

@lru_cache()
def N_counting_matrix(N):
    # N, P = n_counting_matrix_diag(num_qubits)
    NP =  np.array([count(format(i, f'0{N}b')) for i in range(2**N)])
    N,P = NP[:, 0], NP[:, 1]
    # if part == "N":
    #     mat = np.diag(N)
    # elif part == "P":
    #     mat = np.diag(P)
    # elif part == "N,P":
    #     return np.diag(N), np.diag(P)
    # elif part is None or part == "NP":
    #     mat = np.diag(N) + np.diag(P)
    return np.diag(N), np.diag(P)

from math import log2
def sv_count(sv, part=None):
    mat_N, mat_P = N_counting_matrix(int(log2(len(sv))))
    n = sv.conjugate().T @ mat_N @ sv
    p = sv.conjugate().T @ mat_P @ sv
    if part == "N":
        return n
    elif part == "P":
        return p
    elif part == "NP":
        return n + p
    elif part is None or part == "N,P":
        return n, p

def sum_bits_odd_indices(s):
    return sum(int(c) for i, c in enumerate(s) if i % 2 != 0)

def sum_bits_even_indices(s):
    return sum(int(c) for i, c in enumerate(s) if i % 2 == 0)

import numpy as np
from myQC.sym_calc_header import sv2std
def sv2tab(sv, rnd=0, z_fill=8, col = 3, skip_null=True, env="gather*"):
    """
    Convert statevector to LaTeX tab.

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

        # rnder = f"{{:0.{rnd}f}}" if rnd else "{:+.5f}"
        rnder = "{:0." + f"{rnd}f}}" if rnd else "{:0.5f}"
        rnder += " {:+." + f"{rnd}f}}" if rnd else "{:+0.5f}"
        rnder += "i"
        is_null = lambda x: rnd and abs(np.linalg.norm(x)) < 1 / 10**rnd
        for ind, amp in sv.items():
            if skip_null and is_null(amp):
                continue

            # if amp > 0:
            # sign = "+" if amp.real > 0 else "-"
            # output += "+"
            output += f"{ind} & {rnder.format(amp.real, amp.imag)}\\\\\n"
        return output
    else:
        # if isinstance(sv, list) or isinstance(sv, np.ndarray)  :
        # if sv is an array, convert into std dict and call again.
        return sv2tab(sv2std(sv), rnd=rnd, col=col, skip_null=skip_null, env=env)
    raise Exception(f"sv: Wrong var type {type(sv)}.")

tex_ket = lambda x: f"\\ket{{{x}}}"
def sv2tex(sv, rnd=0, z_fill=8, col = 3, skip_null=True, env="gather*", real_only=False):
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
        i = 0

        output = ""
        if real_only:
            rnder = f"{{:+0.{rnd}f}}" if rnd else "{:+.5f}"
        else:
            rnder = "{:0." + f"{rnd}f}}" if rnd else "{:0.5f}"
            rnder += "{:+." + f"{rnd}f}}" if rnd else "{:+0.5f}"
            rnder += "i"
        is_null = lambda x: rnd and abs(np.linalg.norm(x)) < 1 / 10**rnd
        for ind, amp in sv.items():
            if skip_null and is_null(amp):
                continue

            if real_only:
                output += rnder.format(amp.real)
            else:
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
        return sv2tex(sv2std(sv), rnd=rnd, col=col, skip_null=skip_null, env=env, real_only= real_only)
    raise Exception(f"sv: Wrong var type {type(sv)}.")


def sv2fid(*args):
    # If a single argument is provided and it's a tuple, unpack it
    if len(args) == 1 and isinstance(args[0], tuple):
        sv1, sv2 = args[0]
    # If two arguments are provided, use them directly
    elif len(args) == 2:
        sv1, sv2 = args
    else:
        raise ValueError("Invalid arguments. Expected two Statevectors or a tuple of two Statevectors.")
    
    return np.linalg.norm(sv1.conjugate().dot(sv2))**2


if __name__ == "__main__":
    from myQC.encodes_convert import sv_dict2sv
    sv = sv_dict2sv(
        {"111111000000": 1}
    )
    bits = "000001011111"
    print(f'''
This script provides bit-string counting that tells the number of N and P bits in a bit-string.

For example, in the bit-string {bits}:

    N: {count(bits, "N")}, even bits: {sum_bits_even_indices(bits)}
    P: {count(bits, "P")}, odd bits: {sum_bits_odd_indices(bits)}

''')

    print(sv2tex(sv, real_only=True))
    
    print(n_counting_matrix_diag(2))

    # import numpy as np
    # N=12
    # Np_mat = np.diag([count(format(i, f'0{N}b'), 'P') for i in range(2**N)])
    # Nn_mat = np.diag([count(format(i, f'0{N}b'), 'N') for i in range(2**N)])
    # print(sv.conjugate() @ Nn_mat @ sv)

    # dynamically generate N length right-starting 1 0 1 0 ... binary number
    def auto_print_result(func):
        def wrapper(*args, **kwargs):
            res = func(*args, **kwargs)
            print(res)
            return res
        return wrapper

    @auto_print_result
    def get_right_starting_1010(N):
        return int("0101"[:N%4][::-1] + "1010" * (N//4), 2)

    def get_right_starting_0101(N):
        return int("1010"[:N%4][::-1] + "0101" * (N//4), 2)
    N = 12
    def bprint(num):
        print(format(num, f'0{N}b'))
        
    def count_str(s):
        bprint(s)
        bprint(s & get_right_starting_0101(N) )
        return bin(s & get_right_starting_0101(N) ).count('1')
    import numpy as np
    test = lambda x: count_str(x)
    np.sum(test(63))

    def al(binary_str, ndig):
        
        N = bin(binary_str & get_right_starting_0101((ndig))).count('1')
        P = bin(binary_str & get_right_starting_1010((ndig))).count('1')
        print(N, P)

    # from myQC.utils import timing
    # @timing
    # def benchmark(fn, *arg):
    #     for i in range(100000):
    #         fn(*arg)
    # benchmark(al, 63, 12)
    # benchmark(count, bin(63)[2:])
    
    print(n_counting_matrix_diag(4))
    
    def test_sv_count():
        sv = np.array([0]*15 + [1])
        print(sv2std(sv))
        print(sv_count(sv, "N"), sv_count(sv, "P"))
        assert sv_count(sv, "N") == 2 and sv_count(sv, "P") == 2 and sv_count(sv, "N,P") == (2, 2), "Failed"
    test_sv_count()