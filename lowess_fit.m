function ys = lowess_fit(x, y, span)
%LOWESS_FIT Locally weighted linear regression smoother (LOWESS).
%
%  SYNTAX  ys = lowess_fit(x, y, span)
%
%  inputs:  x, y: data vectors (n * 1); NaN in y is ignored as a neighbour
%           span: neighbourhood size, as a fraction of n (span < 1) or as
%                 a number of points (span >= 1)
%
%  output:  ys: smoothed y at each x (n * 1), in the input order
%
%  Each value is the intercept of a weighted linear fit centred on x(i),
%  using the k nearest points (all points tied with the k-th distance are
%  kept) and tri-cube weights scaled by the largest distance in the
%  neighbourhood (Cleveland 1979). Points with the same x share one value.
%  No robustness iterations. For non-uniform x this gives the same result
%  as smooth(x,y,span,'lowess') of the Curve Fitting Toolbox, so the code
%  needs no toolbox for this step.
%
%  Reference: Cleveland, W. S. (1979). Robust locally weighted regression
%  and smoothing scatterplots. J. Am. Stat. Assoc., 74(368), 829-836.
%

x = x(:);
y = y(:);
n = numel(y);

if span < 1
    k = ceil(span * n);
else
    k = floor(span);
end
k = min(k, n);

ys = y;
if n == 0 || k <= 1
    return;
end

% work on x sorted in ascending order
order = (1:n).';
if any(diff(x) < 0)
    [x, order] = sort(x);
    y = y(order);
end

ws = warning('off','MATLAB:rankDeficientMatrix');
restore = onCleanup(@() warning(ws));

valid = ~isnan(y);
small = sqrt(eps);
fit = y;

for i = 1:n

    % repeated x: reuse the previous value
    if i > 1 && x(i) == x(i-1)
        fit(i) = fit(i-1);
        continue;
    end

    % k nearest valid neighbours, keeping ties at the k-th distance
    dist = abs(x - x(i));
    if nnz(valid) <= k
        nb = find(valid);
    else
        dvalid = sort(dist(valid));
        nb = find(valid & dist <= dvalid(k));
    end
    if isempty(nb)
        fit(i) = NaN;
        continue;
    end

    xc = x(nb) - x(i);
    d = abs(xc);
    if max(d) > 0
        d = d / max(d);
    end
    w = (1 - d.^3).^1.5;           % square root of the tri-cube weight
    if all(w < small)
        w(:) = 1;
    end

    A = [w, w .* xc];
    b = w .* y(nb);
    if size(A,1) == size(A,2)      % force a least-squares solution
        coef = [A; zeros(1,2)] \ [b; 0];
    else
        coef = A \ b;
    end
    fit(i) = coef(1);
end

ys(order) = fit;

end
