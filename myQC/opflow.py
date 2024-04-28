
def oprint(op):
    "print SparsePauliOp"
    print("\n".join(f"{k.real:+6.3f} * {p}" for p, k in (-op).to_list()))