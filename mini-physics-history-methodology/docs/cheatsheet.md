# 物理学史与方法论

> Kuhn / Holton / Brush / Popper

```python

def scientific_method():
    """Observation -> Hypothesis -> Prediction -> Experiment -> Theory"""
    return ['Observe','Hypothesize','Predict','Experiment','Analyze','Refine']

def popper_falsifiability(theory, testable_claims):
    """Scientific theories must make falsifiable predictions."""
    return len(testable_claims) > 0

def kuhn_paradigm_shift_phases():
    """Pre-science -> Normal -> Crisis -> Revolution -> New Normal"""
    return ['pre-paradigm','normal science','anomaly','crisis','revolution','new paradigm']

def occam_razor_principle(n_params, fit_quality):
    """Simpler theory preferred if fits equally well."""
    return n_params, fit_quality

def bayesian_inference(P_E_given_H, P_H, P_E):
    """P(H|E) = P(E|H)*P(H)/P(E)"""
    return P_E_given_H*P_H/P_E if P_E > 0 else 0.0

def buckingham_pi(n_vars, n_dims):
    """Number of dimensionless groups = n - k"""
    return n_vars - n_dims

def fermi_estimation(assumptions):
    """Order-of-magnitude estimation: multiply assumptions."""
    return np.prod(assumptions)

def fine_tuning_naturalness(observed, theoretical, tolerance=0.1):
    """|observed/theoretical - 1| < tolerance"""
    return abs(observed/theoretical - 1.0) < tolerance

def reproducibility_check(p_values, threshold=0.05):
    """Check multiple-study reproducibility."""
    return np.mean(np.asarray(p_values) < threshold)

```
