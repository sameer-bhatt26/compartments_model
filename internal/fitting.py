"""Bounded fitting and descriptive k_off profiles for either release model."""

import numpy as np
from scipy.optimize import least_squares


def observations(time, values, sigma=None):
    time, values = np.asarray(time, float), np.asarray(values, float)
    if time.ndim != 1 or values.shape != time.shape or len(time) < 4:
        raise ValueError('Supply at least four paired time/measurement values.')
    if not np.all(np.isfinite(time)) or not np.all(np.isfinite(values)) or np.any(time < 0):
        raise ValueError('Measurements and nonnegative times must be finite.')
    if np.ptp(time) <= 0 or time.max() <= 0:
        raise ValueError('Measurements must span more than one time.')
    if sigma is not None:
        sigma = np.asarray(sigma, float)
        if sigma.shape != values.shape or not np.all(np.isfinite(sigma)) or np.any(sigma <= 0):
            raise ValueError('Every measurement uncertainty must be finite and positive.')
    order = np.argsort(time, kind='stable')
    return time[order], values[order], None if sigma is None else sigma[order]


def fit_parameters(predict, time, values, guess, *, radius, sigma=None,
                   fixed_off=None, upper=None, max_nfev=200):
    """Fit D, v, k_off, or fit D/v while fixing k_off (including exactly zero).

    predict(time, D, v, k_off) returns measurements in the observed units.
    log1p-scaled parameters permit exact zero without poor physical scaling.
    Reported objective is SSE, or weighted SSE when sigma is supplied.
    """
    time, values, sigma = observations(time, values, sigma)
    horizon = time.max()
    scales = np.array([radius**2 / horizon, radius / horizon, 1 / horizon])
    guess = np.asarray(guess, float)
    upper = np.asarray(upper if upper is not None else scales * [1000, 100, 1000], float)
    if (not np.isfinite(radius) or radius <= 0 or guess.shape != (3,) or upper.shape != (3,)
            or not np.all(np.isfinite(guess)) or np.any(guess < 0)
            or not np.all(np.isfinite(upper)) or np.any(upper <= 0)):
        raise ValueError('Use a positive radius, nonnegative guesses and positive finite upper bounds.')
    if np.any(guess > upper):
        raise ValueError('An initial guess exceeds its upper bound; increase the bound.')
    if fixed_off is not None and (not np.isfinite(fixed_off) or not 0 <= fixed_off <= upper[2]):
        raise ValueError('Fixed k_off must lie within its bounds.')
    size = 3 if fixed_off is None else 2
    divisor = sigma if sigma is not None else max(np.max(np.abs(values)), np.finfo(float).tiny)

    def unpack(z):
        p = scales[:size] * np.expm1(z)
        return p if size == 3 else np.r_[p, fixed_off]

    def residual(z):
        prediction = np.asarray(predict(time, *unpack(z)), float)
        if prediction.shape != values.shape or not np.all(np.isfinite(prediction)):
            raise ValueError('The model returned invalid predictions.')
        return (prediction - values) / divisor

    limits = np.log1p(upper[:size] / scales[:size])
    # An all-zero start gives the reflective solver an almost-zero trust radius
    # and can falsely satisfy its step criterion. Start just inside the bounds;
    # the optimum can still approach zero, and comparison includes exact k_off=0.
    start = np.minimum(np.maximum(np.log1p(guess[:size] / scales[:size]), 1e-3), limits * .999)

    def jacobian(z):
        # Absolute scaled steps remain resolvable above ODE error near zero.
        base = residual(z)
        columns = []
        for i in range(size):
            step = min(2e-4 * (1 + abs(z[i])), limits[i] / 2)
            if z[i] + step > limits[i]:
                step = -step
            shifted = z.copy()
            shifted[i] += step
            columns.append((residual(shifted) - base) / step)
        return np.column_stack(columns)

    result = least_squares(residual, start,
                           bounds=(np.zeros(size), limits), jac=jacobian,
                           ftol=1e-8, xtol=1e-8, gtol=1e-8,
                           max_nfev=max_nfev)
    params = unpack(result.x)
    prediction = np.asarray(predict(time, *params), float)
    differences = prediction - values
    objective = float(np.sum((differences / sigma)**2) if sigma is not None
                      else np.sum(differences**2))
    singular = np.linalg.svd(result.jac, compute_uv=False)
    rank = int(np.sum(singular > (singular[0] * 1e-7 if singular[0] else 0)))
    condition = float(singular[0] / singular[-1]) if singular[-1] > 0 else None
    if condition is not None and not np.isfinite(condition):
        condition = None
    return dict(D=float(params[0]), v=float(params[1]), k_off=float(params[2]),
                objective=objective, sse=float(np.sum(differences**2)),
                rmse=float(np.sqrt(np.mean(differences**2))),
                success=bool(result.success), message=result.message,
                evaluations=int(result.nfev), jacobian_rank=rank,
                parameter_count=size, scaled_jacobian_condition=condition,
                at_bounds=[['D', 'v', 'k_off'][i] for i in range(size)
                           if result.active_mask[i] or params[i] >= .999 * upper[i]],
                prediction=prediction.tolist(), residuals=differences.tolist(),
                upper_bounds=upper.tolist())


def compare_models(predict, time, values, guess, *, radius, sigma=None,
                   profile_rates=(), upper=None, max_nfev=200, progress=None):
    """Fit the zero-rate baseline, multiple reversible starts and a rate profile.

    Profile scores and prediction families are descriptive, not confidence
    intervals or a significance test. Zero is a parameter-space boundary.
    """
    time, values, sigma = observations(time, values, sigma)
    horizon = time.max()
    upper = np.asarray(upper if upper is not None else
                       np.array([radius**2 / horizon, radius / horizon, 1 / horizon]) * [1000, 100, 1000])
    options = dict(radius=radius, sigma=sigma, upper=upper, max_nfev=max_nfev)
    report = progress if progress is not None else lambda message: None
    report('Fitting irreversible model (k_off = 0)')
    baseline = fit_parameters(predict, time, values, guess, fixed_off=0, **options)
    report('Irreversible RMSE = {:.6g}; D = {:.6g}, v = {:.6g}'.format(
        baseline['rmse'], baseline['D'], baseline['v']))
    if not baseline['success']:
        raise RuntimeError('Irreversible fit did not converge: ' + baseline['message'])
    # The extended model includes the exact zero-rate optimum as a candidate.
    candidates = [dict(baseline, parameter_count=3, jacobian_rank=None,
                       scaled_jacobian_condition=None, at_bounds=['k_off'],
                       message='Best fit is the nested irreversible solution.')]
    starts = np.unique([max(float(guess[2]), .1 / horizon), 1 / horizon, 10 / horizon])
    for rate in starts:
        rate = min(rate, .9 * upper[2])
        report('Fitting reversible model from k_off = {:.4g}'.format(rate))
        fit = fit_parameters(predict, time, values, [baseline['D'], baseline['v'], rate], **options)
        candidates.append(fit)
        report('Reversible RMSE = {:.6g}; k_off = {:.6g}'.format(fit['rmse'], fit['k_off']))
    successful = [item for item in candidates if item['success']]
    best = min(successful, key=lambda item: item['objective'])
    rates = np.unique(np.r_[0., np.asarray(profile_rates, float), best['k_off']])
    if np.any(~np.isfinite(rates)) or np.any(rates < 0) or np.any(rates > upper[2]):
        raise ValueError('Profile rates must be finite, nonnegative and within the k_off bound.')
    profile = []
    for rate in rates:
        report('Profiling k_off = {:.4g}'.format(rate))
        if rate == 0:
            fit = baseline.copy()
        else:
            fit = fit_parameters(predict, time, values, [best['D'], best['v'], rate],
                                 fixed_off=float(rate), **options)
        profile.append(fit)
    # A profile fit can improve on a locally optimized reversible fit.
    for fit in profile:
        if fit['success'] and fit['objective'] < best['objective']:
            refined = fit_parameters(predict, time, values,
                                     [fit['D'], fit['v'], fit['k_off']], **options)
            candidates.append(refined)
            if refined['success'] and refined['objective'] < best['objective']:
                best = refined
            if fit['objective'] < best['objective']:
                best = dict(fit, parameter_count=3, jacobian_rank=None,
                            scaled_jacobian_condition=None,
                            message='Best candidate found by the fixed-rate profile; joint optimum not certified.')
    if not any(fit['k_off'] == best['k_off'] for fit in profile):
        profile.append(dict(best, parameter_count=2, message='Profile point at the best joint fit.'))
        profile.sort(key=lambda fit: fit['k_off'])
    for fit in profile:
        fit['delta_objective'] = fit['objective'] - best['objective']
    warnings = []
    if not any(fit['success'] for fit in candidates[1:]):
        warnings.append('No positive-rate joint fit converged; only the irreversible fit is reliable.')
    if best['at_bounds']:
        warnings.append('The best fit is at a parameter bound: ' + ', '.join(best['at_bounds']))
    if best['jacobian_rank'] is not None and best['jacobian_rank'] < 3:
        warnings.append('The reversible fit has a rank-deficient local sensitivity matrix.')
    if any(not fit['success'] for fit in profile):
        warnings.append('Some profile fits did not converge and are excluded from prediction curves.')
    return dict(irreversible=baseline, reversible=best, profile=profile,
                attempts=candidates, weighted=sigma is not None,
                warnings=warnings,
                time=time.tolist(), observed=values.tolist(),
                sigma=None if sigma is None else sigma.tolist(),
                note='Profile curves are sensitivity analyses, not confidence bands. '
                     'No significance claim is made at the k_off = 0 boundary.')
