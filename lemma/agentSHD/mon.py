from fractions import Fraction as Fr
t = Fr(2, 3)
def Phi(n, k):   # Phi1_n on a Pauli string of support k (operator norm convention X = P)
    return 2 ** n * ((1 - t) ** (n - k) * (1 + t) ** k - (1 + t)) + (t * 4 ** n if k == 0 else 0)
def Delta(n, k):
    rhs = Fr(n - k, n) * 2 * Phi(n - 1, k) if k < n else 0
    if k > 0: rhs += Fr(k, n) * Fr(2, 3) * Phi(n - 1, k - 1)
    return Phi(n, k) - rhs
if __name__ == "__main__":
 for n in range(2, 9):
    print(n, [float(Delta(n, k) / 2 ** n) for k in range(n + 1)])
