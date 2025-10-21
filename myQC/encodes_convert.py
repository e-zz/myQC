import numpy as np
from qiskit.quantum_info import Statevector as SV

factor = 1 / np.sqrt(2)

bit2int = lambda x: int(x, 2)

def to_sv(sv_: str | dict, **kwargs):
    if isinstance(sv_, str):
        sv_ = {sv_: 1}
        return sv_dict2sv(sv_, **kwargs)
    elif isinstance(sv_, dict):
        return sv_dict2sv(sv_, **kwargs)
    else:
        raise ValueError("sv_ should be either a string or a dict")
    
def sv_dict2sv(sv_dict, norm_tol=1e-4, renorm=True, qiskit_sv = False):
    """ convert a sv in dict form to a numpy array:
    {'00': 0.5, '01': 0.5, '10': 0.5, '11': 0.5} -> [0.5, 0.5, 0.5, 0.5]
    """ 
    if not sv_dict:
        raise ValueError("sv_dict is empty")
    
    sv = np.zeros(2**len(list(sv_dict.keys())[0]), dtype=complex)
    for key, val in sv_dict.items():
        sv[bit2int(key)] += val
    
    norm = np.linalg.norm(sv)
    # if norm is not close to 1, then warn the user
    if abs(norm - 1) > norm_tol :
        print(f"Warning: the norm of the statevector is {norm}, not 1") 
    
    if renorm:
        sv = sv / norm
    if qiskit_sv:
        sv = SV(sv)
    return sv


def bit2vec(bits, num_qubits=None):
    """Convert bitstring in standard binary encoding to a vector in standard binary basis
    '11' -> [0,0,0,1]
    """

    # TODO check if better accuracy is nece
    # TODO support '++++' state? maybe I could use statevector.from_label and then use to_matrix or sth.
    plus = bits.find("+")
    minus = bits.find("-")
    if num_qubits and len(bits) < num_qubits:
        bits = (num_qubits - len(bits)) * "0" + bits
    elif not num_qubits:
        num_qubits = len(bits)

    if plus > -1:
        # get expansion at '+'
        sv0 = bits[:plus] + "0" + bits[plus + 1 :]
        sv1 = bits[:plus] + "1" + bits[plus + 1 :]
        return factor * (bit2vec(sv0) + bit2vec(sv1))
    elif minus > -1:
        # get expansion at '+'
        sv0 = bits[:minus] + "0" + bits[minus + 1 :]
        sv1 = bits[:minus] + "1" + bits[minus + 1 :]
        return factor * (bit2vec(sv0) - bit2vec(sv1))
    else:
        res = np.zeros(2**num_qubits)
        res[int(bits, 2)] = 1
        return res


def vec2bit(vec, rnd=None, skip_null=True):
    """Convert bitstring in standard binary encoding to a vector in standard binary basis
    [0,0,0,1] -> {'11':1}

    maybe we should make
    [0,1/2,0,1/4] -> {'01':1/2, '11':1/4}

    but right now we don't need to bother
    """
    num_qubits = int(np.log2(len(vec)))

    int2bit = "{0:0" + f"{num_qubits}b}}"
    # it gives a format string like {0:08b}

    if rnd is not None:
        _vec = np.round(vec, decimals=rnd)
    else:
        _vec = np.array(vec)

    if skip_null:
        sv_dict = {int2bit.format(i): _vec[i] for i in _vec.nonzero()[0]}
    else:
        sv_dict = {int2bit.format(i): _vec[i] for i in _vec}

    return sv_dict


def int2bin(i, zfill=8):
    bi = bin(i)[2:]
    padded_binary = bi.zfill(zfill)
    return padded_binary

def user_sv_converter(sv, short_circuit=True, return_sv=False):
    '''Convert user-friendly sv format to machine friendly format, which for now is

    ```
    sv = '00'
    user_sv_converter(sv) 
    >>> [1 0 0 0]

    sv = {'00':1, '11': 1}  # GHZ state (not normalized)
    user_sv_converter(sv) 
    >>> [1/sqrt(2) 0 0 1/sqrt(2)] , normalization is forced
    ```
    
    Args: 
        sv (dict|str|others): sv to be converted into array
    
    Optional: 
        short_circuit (boolean): whether to return the sv in the case of failing to convert
    '''
    
    if return_sv:
        to_sv = lambda x: SV(x)
    else:
        to_sv = lambda x: x

    try:
        if isinstance(sv, str):
            # sv is str
            return to_sv(bit2vec(sv))
        elif isinstance(sv, dict):
            # sv is dict
            return to_sv(sv_dict2sv(sv))
    except:
        pass

    if short_circuit:
        # if sv is neither a string or a dict, or exception happens, and short_circuit is False, return the input
        # Otherwise, return None
        return sv



b2v = bit2vec
i2b = int2bin
v2b = vec2bit
if __name__ == "__main__":
    print(bit2vec("111-"))
    print
