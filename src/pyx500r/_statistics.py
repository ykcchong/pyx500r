"""Student-t probability calculation used by the SCIEX outlier test."""

from math import exp, log


def _log_gamma(x):
    coefficients = (
        76.18009172947146,
        -86.50532032941678,
        24.01409824083091,
        -1.231739572450155,
        0.001208650973866179,
        -5.395239384953e-6,
    )
    shifted = x + 5.5
    term = shifted - (x + 0.5) * log(shifted)
    series, denominator = 1.000000000190015, x
    for coefficient in coefficients:
        denominator += 1
        series += coefficient / denominator
    return -term + log(2.5066282746310007 * series / x)


def _beta_fraction(a, b, x):
    c = 1.0
    d = 1.0 - (a + b) * x / (a + 1)
    d = 1 / (1e-30 if abs(d) < 1e-30 else d)
    result = d
    for iteration in range(1, 101):
        twice = 2 * iteration
        first = iteration * (b - iteration) * x / ((a - 1 + twice) * (a + twice))
        second = (
            -(a + iteration) * (a + b + iteration) * x / ((a + twice) * (a + 1 + twice))
        )
        for coefficient in (first, second):
            d = 1 + coefficient * d
            c = 1 + coefficient / c
            if abs(d) < 1e-30:
                d = 1e-30
            if abs(c) < 1e-30:
                c = 1e-30
            d = 1 / d
            change = d * c
            result *= change
        if abs(change - 1) < 3e-7:
            return result
    return float("nan")


def student_t_pvalue(t, degrees_of_freedom):
    """Two-tailed p-value, retaining the reference approximation/tolerance."""
    a, b = degrees_of_freedom / 2, 0.5
    x = degrees_of_freedom / (degrees_of_freedom + t * t)
    scale = (
        0.0
        if x in (0, 1)
        else exp(
            _log_gamma(a + b)
            - _log_gamma(a)
            - _log_gamma(b)
            + a * log(x)
            + b * log(1 - x)
        )
    )
    if x < (a + 1) / (a + b + 2):
        return scale * _beta_fraction(a, b, x) / a
    return 1 - scale * _beta_fraction(b, a, 1 - x) / b
