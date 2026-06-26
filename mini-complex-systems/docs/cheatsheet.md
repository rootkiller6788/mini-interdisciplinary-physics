# 复杂系统

> Santa Fe Institute / Strogatz / Barabasi

```python

def logistic_map(x, r):
    """x_{n+1} = r*x_n*(1-x_n)"""
    return r*x*(1.0-x)

def feigenbaum_delta():
    """delta = 4.669201609..."""
    return 4.669201609

def scale_free_degree_dist(k, gamma=2.5):
    """P(k) ~ k^(-gamma)"""
    return k**(-gamma)

def watts_strogatz_clustering(C, L, C_rand, L_rand):
    """Small-world: C >> C_rand and L ~ L_rand"""
    return {'C_ratio':C/C_rand, 'L_ratio':L/L_rand}

def sandpile_avalanche_P(s, tau=1.1):
    """P(s) ~ s^(-tau) (SOC)"""
    return s**(-tau)

def kuramoto_order_parameter(theta_i):
    """r = |sum(exp(i*theta_j))|/N"""
    return abs(np.sum(np.exp(1j*np.asarray(theta_i))))/len(theta_i)

def network_diameter_random_graph(N, k):
    """L ~ ln(N)/ln(k)"""
    return np.log(N)/np.log(k)

def percolation_threshold_square():
    """p_c = 0.592746 for 2D square lattice"""
    return 0.592746

def cellular_automaton_rule110(a, b, c):
    """Rule 110: Turing-complete elementary CA"""
    return (a & ~b & c) ^ (a & b & ~c) ^ (~a & b & c) ^ (~a & b & ~c)

```
