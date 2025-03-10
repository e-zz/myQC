# %%
def oprint(op):
    "print SparsePauliOp"
    print("\n".join(f"{k.real:+6.3f} * {p}" for p, k in (-op).to_list()))
    
from qiskit_nature.second_q.operators import FermionicOp
from qiskit_nature.second_q.mappers import JordanWignerMapper
from qiskit.quantum_info import SparsePauliOp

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


def op_sz(Nb):
    N=Nb*4
    return hamming_weight(N, w = [(-1)**i/2 for i in range(N)])

def op_tz(Nb):
    N=Nb*4
    return hamming_weight(N, w = [(-1)**(i//2)/2 for i in range(N)])

@jwt
def op_splus(Nb):
    N=Nb*4
    return sum(
        [
            FermionicOp(
                {
                    f"+_{2*i} -_{2*i+1}": 1,
                },
                num_spin_orbitals=N,
            )
            for i in range(N//2)
        ]
    )

@jwt
def op_tplus(Nb):
    N=Nb*4
    return sum(
        [
            FermionicOp(
                {
                    f"+_{2*i} -_{2*i+1}": 1,
                },
                num_spin_orbitals=N,
            )
            for i in range(N//2)
        ]
    )

@jwt
def op_sminus(Nb):
    N=Nb*4
    return sum(
        [
            FermionicOp(
                {
                    f"+_{2*i+1} -_{2*i}": 1,
                },
                num_spin_orbitals=N,
            )
            for i in range(N//2)
        ]
    )

def op_s2(Nb, method='squared sum'):
    '''
    method: 
        'squared sum': sx^2 + sy^2 + sz^2
    '''
    if method == 'squared sum':
        sp = op_splus(Nb)
        sm = op_sminus(Nb)
        
        sz = op_sz(Nb)
        sx = (sm+sp)/2
        sy = (sm-sp)*1j/2
        return sx**2+sy**2+sz**2

def op_s2_v1(Nb):
    ''' Another representation of Total Spin oeprator.
    $\hat{S}^{2}=\frac{3n_{q}}{4}+\frac{1}{2}\sum_{i<j,j=0}^{n_{q}-1}(X_{i}X_{j}+Y_{i}Y_{j}+Z_{i}Z_{j}).$

    Warning: Not sure if it works in Fock space.
    '''
    N = 4*Nb
    op_n = op_num(Nb)
    
    op_exchange = SparsePauliOp.from_sparse_list(
        sum(
            [
                [
                    ('XX', [i,j], 1),
                    ('YY', [i,j], 1),
                    ('ZZ', [i,j], 1),
                ]
                for i in range(N)
                for j in range(i)
            ],
            start=[]
        ),
        num_qubits=N
    )
    
    return op_n * 3/4 + op_exchange / 2
    
def op_spin_exchange(N):

    op_exchange = SparsePauliOp.from_sparse_list(
        sum(
            [
                [
                    ('II', [i,j], 1),
                    ('XX', [i,j], 1),
                    ('YY', [i,j], 1),
                    ('ZZ', [i,j], 1),
                ]
                for i in range(N)
                for j in range(i)
            ],
            start=[]
        ),
        num_qubits=N
    )

    return op_exchange/2

def op_s2_v2(Nb):
    ''' Another representation of Total Spin oeprator.
    $\hat{\bf S}^{2}={\frac{n_{q}(4-n_{q})}{4}}+\sum_{i<j,j=0}^{n_{q}-1}\hat{P}_{i j},$$

    Warning: Not sure if it works in Fock space.
    '''
    N = 4*Nb
    op_n = op_num(Nb)
    
    return op_n - op_n**2 / 4 + op_spin_exchange(N) / 2


def op_t2(Nb, method='squared sum'):
    '''
    method: 
        'squared sum': sx^2 + sy^2 + sz^2
    '''
    if method == 'squared sum':
        tp = op_tplus(Nb)
        tm = op_tminus(Nb)
        
        tz = op_tz(Nb)
        tx = (tm+tp)/2
        ty = (tm-tp)*1j/2
        return tx**2+ty**2+tz**2

if __name__ == "__main__":
    
    def show_fermionic_op_order_matters():
        'A test showing the importance of order of FermionicOp'
        A = mapper.map(FermionicOp({"+_0 -_1": 1}, num_spin_orbitals=2))
        B = mapper.map(FermionicOp({"-_1 +_0": 1}, num_spin_orbitals=2))
        assert A == B, f"{A} != {B}"
    
    from myQC.diag import diag_op
    def diag_op_s2(op_s = op_s2):
        Nb = 1
        op = op_s(Nb)
        mat = op.to_matrix()
        return diag_op(mat) #e, ev

# %%
        
    from qiskit.quantum_info import Statevector as SV

    op_tested = op_s2_v2
    
    e,ev=diag_op_s2(op_s=op_tested)
    for _e, v  in zip(e,ev):
        print(_e, SV(v).to_dict(decimals=3))
    
    # %%
    
    from myQC.encodes_convert import sv_dict2sv
    
    sv_tested = {
        '0000':1
        }


    sv = sv_dict2sv(
            sv_tested,
            qiskit_sv=True
        )
    
    Nb=1
    print(
        f'''
    Results

        sv = {sv_tested}
        <sv|S^2|sv> =  {sv.expectation_value(op_tested(Nb))}
        '''
    )
    
    ev_n = sv.expectation_value(op_num(Nb)).real
    ev_exch = sv.expectation_value(op_spin_exchange(Nb*4)).real
    print(
        f'''
        <N> = {ev_n}
        <Pij> = {ev_exch}
        '''
    )
    

    