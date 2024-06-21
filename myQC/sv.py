# %%
def count(binary_str, position_type):
    bits = list(map(int, binary_str))  # Reverse and convert to list of bits
    # position = 0 if position_type == 'even' else 1
    # position = [0,1] if position_type == 'N' else [2,3]
    # return sum(bits[i] for i in range(position, len(bits), 2))
    if position_type == 'P':
        # print([i for i in range(len(bits)) if i%4 // 2])
        return  sum([bits[i] for i in range(len(bits)) if i%4 // 2])
    if position_type == 'N':
        # print([i for i in range(len(bits)) if not i%4 // 2])
        return  sum([bits[i] for i in range(len(bits)) if not i%4 // 2])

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
        output = ""
        i = 0

        rnder = f"{{:0.{rnd}f}}" if rnd else "{:.5f}"
        if not real_only:
            # rnder = "{:0." + f"{rnd}f}}" if rnd else "{:0.5f}"
            rnder += "{:+." + f"{rnd}f}}" if rnd else "{:+0.5f}"
            rnder += "i"
        is_null = lambda x: rnd and abs(np.linalg.norm(x)) < 1 / 10**rnd
        for ind, amp in sv.items():
            if skip_null and is_null(amp):
                continue

            output += "+"
            if real_only:
                output += rnder.format(amp.real)
            else:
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

if __name__ == "__main__":
    from myQC.encodes_convert import sv_dict2sv
    sv = sv_dict2sv(
        {"111111000000": 1}
    )
    bits = "000001011111"
    print(count(bits, "N"), sum_bits_even_indices(bits))
    print(count(bits, "P"), sum_bits_odd_indices(bits))

    print(sv2tex(sv, real_only=True))

    # import numpy as np
    # N=12
    # Np_mat = np.diag([count(format(i, f'0{N}b'), 'P') for i in range(2**N)])
    # Nn_mat = np.diag([count(format(i, f'0{N}b'), 'N') for i in range(2**N)])
    # print(sv.conjugate() @ Nn_mat @ sv)
# %%
