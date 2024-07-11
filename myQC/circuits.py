
from qiskit import QuantumRegister, ClassicalRegister, QuantumCircuit
def QC(n, nc=0):
    r = QuantumRegister(n)
    if nc:
        rc = ClassicalRegister(nc)
        return QuantumCircuit(r, rc), r, rc
    return QuantumCircuit(r), r