
from qiskit import QuantumRegister, ClassicalRegister, QuantumCircuit
def QC(n, nc=0):
    '''
    
    Parameters
    ----------
    n : int
        Number of qubits.
    nc : int, optional
        Number of classical bits. The default is 0.

    Returns
    -------
    QuantumCircuit
    QuantumRegister


    '''
    r = QuantumRegister(n)
    if nc:
        rc = ClassicalRegister(nc)
        return QuantumCircuit(r, rc), r, rc
    return QuantumCircuit(r), r