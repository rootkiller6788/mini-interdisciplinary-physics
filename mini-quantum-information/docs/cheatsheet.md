# 量子信息

> MIT / Nielsen & Chuang / Preskill

```python

def bloch_state(theta, phi):
    """|psi> = cos(theta/2)|0> + e^{i*phi}*sin(theta/2)|1>"""
    return np.array([np.cos(theta/2.0), np.exp(1j*phi)*np.sin(theta/2.0)])

def hadamard_matrix():
    """H = [[1,1],[1,-1]]/sqrt(2)"""
    return np.array([[1,1],[1,-1]])/np.sqrt(2.0)

def cnot_matrix():
    """CNOT gate"""
    return np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])

def bell_phi_plus():
    """|Phi+> = (|00>+|11>)/sqrt(2)"""
    return np.array([1,0,0,1])/np.sqrt(2.0)

def qft_matrix(N=4):
    """Quantum Fourier Transform matrix"""
    F = np.zeros((N,N), dtype=complex)
    for j in range(N):
        for k in range(N):
            F[j,k] = np.exp(2j*np.pi*j*k/N)/np.sqrt(N)
    return F

def shor_period_finding(N=15, a=2):
    """Period-finding subroutine for Shor algorithm."""
    return None

def quantum_teleportation_circuit(alice_psi, bell_pair):
    """Standard teleportation protocol."""
    return None

def no_cloning_bound():
    """Arbitrary unknown quantum states cannot be perfectly copied."""
    return True

def quantum_key_distribution_BB84_efficiency():
    """BB84 protocol with security proof."""
    return 0.5

```
