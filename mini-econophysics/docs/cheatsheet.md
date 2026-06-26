# 经济物理

> Santa Fe Institute / Mantegna & Stanley

```python

def geometric_brownian_motion(S0, mu, sigma, T, N):
    """S_t = S0*exp((mu-sigma^2/2)*T + sigma*sqrt(T)*Z)"""
    dt = T/N
    Z = np.random.normal(0, 1)
    W = np.sqrt(T)*Z
    return S0*np.exp((mu-sigma**2/2.0)*T + sigma*W)

def black_scholes_call(S, K, T, r, sigma):
    """European call option price."""
    from scipy.stats import norm
    d1 = (np.log(S/K) + (r+sigma**2/2.0)*T)/(sigma*np.sqrt(T))
    d2 = d1 - sigma*np.sqrt(T)
    return S*norm.cdf(d1) - K*np.exp(-r*T)*norm.cdf(d2)

def power_law_pdf(x, x_min, alpha):
    """P(x) = (alpha-1)/x_min*(x/x_min)^(-alpha)"""
    return (alpha-1.0)/x_min*(x/x_min)**(-alpha)

def hurst_exponent_R_S(R_S_vals, n_vals):
    """E[R/S] ~ C*n^H"""
    return np.polyfit(np.log(n_vals), np.log(R_S_vals), 1)[0]

def garch_sigma2(omega, alpha, beta, r2_lag, sigma2_lag):
    """sigma_t^2 = omega + alpha*r_{t-1}^2 + beta*sigma_{t-1}^2"""
    return omega + alpha*r2_lag + beta*sigma2_lag

def marcenko_pastur_bounds(q):
    """lambda_plus = (1+sqrt(q))^2, lambda_minus = (1-sqrt(q))^2"""
    return (1.0-np.sqrt(q))**2, (1.0+np.sqrt(q))**2

def pareto_wealth_distribution(w, w_min, alpha=1.5):
    """P(w) ~ w^(-alpha-1)"""
    return w**(-alpha-1.0)

def beta_from_capm(r_i, r_m, r_f):
    """beta_i = Cov(r_i,r_m)/Var(r_m)"""
    return None

```
