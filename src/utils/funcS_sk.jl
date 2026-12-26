"""
Description: Compute the integral of funcS_sk for SK plasma model.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2026-02-20
Changelog:
2026-02-22: Initial version of funcS_sk with optimized numerical integration and Bessel function handling.

example:
@inline funcS(Jnum, dJnum, num, den, betas) = funcS_sk(n, kappas, lambdas, betas, Jnum, dJnum, num, den, EPS0)
S1_sk = kappas(s) / (kappas(s) + 0.5) * funcS(2.0, 0.0, 1.0, 0.5, 1.0);
S2_sk = kappas(s) / (kappas(s) + 0.5) * funcS(2.0, 0.0, 1.0, 0.5, beta_sk);
S3_sk = funcS(2.0, 0.0, 1.0, 1.5, 1.0)
S4_sk = funcS(2.0, 0.0, 1.0, 1.5, beta_sk)
S5_sk = funcS(1.0, 1.0, 2.0, 1.5, 1.0)
S6_sk = funcS(0.0, 2.0, 3.0, 1.5, 1.0)
Jnum: the Jnum-th power of Bessel function
Jpnum: the Jpnum-th power of the derivative of Bessel function
num: numerator number
den: denominator number
"""

using Bessels: besselj        # Optimized Bessel functions (faster than SpecialFunctions)
using QuadGK         # Adaptive Gauss-Kronrod integration
using SpecialFunctions: loggamma # Only need loggamma from here


# Optimized fast_pow: Added fast and safe handling for Float-typed integers (e.g., 3.0)
@inline function fast_pow(x, p::Float64)
    p == 0.0 && return 1.0
    p == 1.0 && return x
    p == 2.0 && return x * x
    p == 3.0 && return x * x * x
    p == 4.0 && return (x2 = x*x; x2*x2)

    # In physical models, exponents are often given as floats like 2.0 or 3.0.
    # Casting to Int prevents DomainError when evaluating x^Float64 for x < 0,
    isinteger(p) && return x^Int(p)
    # Fallback for non-integer powers:
    # Prevents DomainError by catching negative x, returning NaN if undefined.
    return x > 0.0 ? x^p : (x == 0.0 ? 0.0 : NaN)
end



function funcS_sk(
    n::Int, 
    kappa_sk::Int, 
    lambda_sk::Float64, 
    beta_sk::Float64, 
    p1::Float64, p2::Float64, 
    p3::Float64, p4::Float64, 
    EPS0::Float64;
    rtol=1e-10, atol=0.0) # Slightly relaxed tolerances for significant speedup

  
    # 1. Precompute coefficients (invariant during integration)
    # Precompute exponents for the integrand
    # exp_num = p3
    exp_den = kappa_sk + p4

    # Pre-determine which branch to use to avoid 'if' overhead inside the integrand
    if lambda_sk > EPS0
        # Precompute constants for the lambda_sk > EPS0 case
        S0 = (kappa_sk^2 - 0.25) / kappa_sk^2
        inv_lam_kappa = 0.5 / (lambda_sk * beta_sk * kappa_sk)

        # Define the integrand closure
        f_integrand = (x) -> begin
            # Calculate Jn and use recurrence for derivative
            jn = besselj(n, x)
            # [Speed & Accuracy Secret]: Conditional derivative calculation
            # For extremely small x (< 1e-8), the standard formula `(n/x)*jn` can cause 
            # division-by-zero or massive precision loss. We use the safe, division-free 
            # formula here. For all other x, we use the faster standard formula to save 
            # one expensive `besselj` evaluation per integration step!
            djn = if x < 1e-8
                n == 0 ? -besselj(1, x) : 0.5 * (besselj(n - 1, x) - besselj(n + 1, x))
            else
                (n / x) * jn - besselj(n + 1, x)
            end

            # Efficiency: fast_pow is significantly faster for small p values
            num = fast_pow(jn, p1) * fast_pow(djn, p2) * fast_pow(x, p3)
            den = (1.0 + x^2 * inv_lam_kappa)^exp_den
            return num / den
        end
    else
        # Precompute constants for the lam <= EPS0 case
        sqrt_2lam = sqrt(2.0 * lambda_sk)
        S0 = (kappa_sk^2 - 0.25) / kappa_sk^2 * fast_pow(sqrt_2lam, p3+1)
        inv_kappa = 1.0 / (beta_sk * kappa_sk)

        f_integrand = (x) -> begin
            arg = x * sqrt_2lam
            jn = besselj(n, arg)
            # Derivative chain rule: d/dx [Jn(a*x)] = a * J'n(ax)
            # Original code used dJn(x*sqrt(2lam)), implying derivative of the function itself
            # djn = (n / arg) * jn - besselj(n + 1, arg)
            # [Crucial Fix]: Division-free derivative formula.
            # Avoids `(n/x)*jn - besselj(n+1,x)` which causes underflow/division-by-zero near x=0.
            djn = n == 0 ? -besselj(1, arg) : 0.5 * (besselj(n - 1, arg) - besselj(n + 1, arg))

            num = fast_pow(x, p3) * fast_pow(jn, p1) * fast_pow(djn, p2)
            den = (1.0 + x^2 * inv_kappa)^exp_den
            return num / den
        end
    end


    # 2. Perform Numerical Integration
    # QuadGK handles (0, Inf) by internal variable transformation
    # Reduced tolerance (e.g., 1e-10) is usually sufficient for physical models
    res, _ = quadgk(f_integrand, 0.0, Inf, rtol=rtol, atol=atol)
    

    return S0 * res
end
