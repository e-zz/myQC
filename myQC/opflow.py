
def oprint(op):
    "print SparsePauliOp"
    print("\n".join(f"{k.real:+6.3f} * {p}" for p, k in (-op).to_list()))
    
from qiskit_nature.second_q.operators import FermionicOp
from qiskit_nature.second_q.mappers import JordanWignerMapper

mapper = JordanWignerMapper()

def jwt(func):
    def wrapper(*args, **kwargs):
        return mapper.map(func(*args, **kwargs))

    return wrapper

@jwt
def hamming_weight(N, w=None):
    '''
    When `w = None`, it returns the `hamming_weight` operator that counts the total 1-s in a bitstring.
    
    Otherwise, return weighted sum of 
    $\sum_{i=0}^{N-1} w_i a^\dag_i a_i$
    '''

    if w is None:
        w = [1]*N 
    return sum(
        [
            FermionicOp(
                {
                    f"+_{i} -_{i}": w[i],
                },
                num_spin_orbitals=N,
            )
            for i in range(N)
        ]
    )


def op_num(Nb):
    '''Total particle number operator of `Nb` blocks'''
    return hamming_weight(Nb*4)

def op_num_neutron(Nb):
    return hamming_weight(Nb*4, w = [1, 1, 0, 0]*Nb)

def op_num_proton(Nb):
    return hamming_weight(Nb*4, w = [0, 0, 1, 1]*Nb)

if __name__ == "__main__":
    from qiskit_nature.second_q.operators import FermionicOp
    
    def show_fermionic_op_order_matters():
        'A test showing the importance of order of FermionicOp'
        A = mapper.map(FermionicOp({"+_0 -_1": 1}, num_spin_orbitals=2))
        B = mapper.map(FermionicOp({"-_1 +_0": 1}, num_spin_orbitals=2))
        assert A == B, f"{A} != {B}"