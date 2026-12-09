function [xbest, fbest, curve, info] = SCO(fobj, LB, UB, D, MaxFEs)
% SCO  Snow Cornice Optimization, version 1.0.0
%
%   [xbest, fbest, curve, info] = SCO(fobj, LB, UB, D, MaxFEs) minimises
%   fobj over the box [LB, UB] in D dimensions with at most MaxFEs
%   function evaluations.
%
%   fobj    handle to the objective function (row vector in, scalar out)
%   LB, UB  lower and upper bounds (scalars or vectors of length D)
%   D       number of decision variables
%   MaxFEs  maximum number of function evaluations
%
%   xbest   best solution found
%   fbest   objective value of xbest
%   curve   best objective value after each function evaluation
%   info    evaluations, iterations, vortex events and final population size
%
%   SCO is built on the L-SHADE framework. See README.md for the reference.
%   Ahmad Ghiaskar, Toronto Metropolitan University. MIT Licence.
if nargin < 5
    error('SCO:input', 'Usage: [xbest, fbest, curve, info] = SCO(fobj, LB, UB, D, MaxFEs)');
end
validateattributes(D, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'}, 'SCO', 'D');
validateattributes(MaxFEs, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'}, 'SCO', 'MaxFEs');
if ~isa(fobj, 'function_handle')
    error('SCO:fobj', 'fobj must be a function handle.');
end
D = double(D);
MaxFEs = double(MaxFEs);
LB = reshape(LB, 1, []);
UB = reshape(UB, 1, []);
if isscalar(LB)
    LB = repmat(LB, 1, D);
end
if isscalar(UB)
    UB = repmat(UB, 1, D);
end
if numel(LB) ~= D || numel(UB) ~= D || any(UB <= LB)
    error('SCO:bounds', 'LB and UB must be scalars or vectors of length D with UB > LB.');
end
R = UB - LB;
lu = [LB; UB];

NP_init = max(4, round(18 * D));
NP_min = 4;
H = 10;
pbr_init = 0.18;
pbr_end = 0.04;
beta = 1.5;

fe = 0;
fcur = inf;
curve = nan(1, MaxFEs);

NP = NP_init;
pop = LB + rand(NP, D) .* R;
fit = inf(NP, 1);
for i = 1:NP
    if fe >= MaxFEs
        break
    end
    fit(i) = evaluate(pop(i, :));
end
[fbest, ib] = min(fit);
xbest = pop(ib, :);

A = zeros(0, D);
M_F = 0.3 * ones(H, 1);
M_CR = 0.5 * ones(H, 1);
kpos = 1;
npc = 0;
ppc = 0;
prev = fbest;
ps = 0.6;
vtb = max(15, round(MaxFEs / (NP_init * 20)));
iter = 0;
nvortex = 0;

while fe < MaxFEs
    iter = iter + 1;
    prog = fe / MaxFEs;
    s = cos(pi / 2 * prog);
    rcpp = 0.006 + 0.02 * prog;

    NPn = max(round(NP_min + (NP_init - NP_min) * (1 - prog)), NP_min);
    if NPn < NP
        [~, ws] = sort(fit, 'descend');
        keep = setdiff(1:NP, ws(1:NP - NPn));
        pop = pop(keep, :);
        fit = fit(keep);
        NP = NPn;
    end
    A_max = round(1.4 * NP);

    pNP = max(2, round((pbr_init - (pbr_init - pbr_end) * prog) * NP));
    [~, srt] = sort(fit, 'ascend');
    PA = [pop; A];
    NPA = size(PA, 1);
    SF = [];
    SCR = [];
    Sdf = [];

    for i = 1:NP
        if fe >= MaxFEs
            break
        end
        x = pop(i, :);
        if rand < 0.30
            xg = xbest;
        else
            xg = pop(srt(randi(pNP)), :);
        end
        if rand < ps
            sal = true;
            mi = ceil(H * rand);
            F = M_F(mi) + 0.1 * tan(pi * (rand - 0.5));
            while F <= 0
                F = M_F(mi) + 0.1 * tan(pi * (rand - 0.5));
            end
            F = min(F, 1);
            CR = min(max(M_CR(mi) + 0.1 * randn, 0), 1);
            r1 = pick(NP, i, []);
            r2 = pick(NPA, i, r1);
            v = x + F * (xg - x) + F * (pop(r1, :) - PA(r2, :));
            v = repair(v, x, lu);
            mask = rand(1, D) <= CR;
            mask(randi(D)) = true;
            u = x;
            u(mask) = v(mask);
        else
            sal = false;
            nd = max(1, ceil(D * s * 0.3));
            dims = randperm(D, min(nd, D));
            u = x;
            for kd = 1:numel(dims)
                j = dims(kd);
                L = levy(beta);
                L = sign(L) * min(abs(L), 3);
                dr = sign(xbest(j) - x(j));
                if dr == 0
                    dr = 2 * round(rand) - 1;
                end
                u(j) = x(j) + dr * s * abs(L) * R(j) * 0.04;
            end
            u = repair(u, x, lu);
        end

        fu = evaluate(u);
        if fu < fit(i)
            A(end + 1, :) = x;
            if sal
                SF(end + 1) = F;
                SCR(end + 1) = CR;
                Sdf(end + 1) = fit(i) - fu;
            end
            pop(i, :) = u;
            fit(i) = fu;
            if fu < fbest
                fbest = fu;
                xbest = u;
            end
        end
    end

    if ~isempty(SF) && sum(Sdf) > 0 && all(isfinite(Sdf))
        w = Sdf / sum(Sdf);
        M_F(kpos) = sum(w .* SF .^ 2) / (sum(w .* SF) + eps);
        M_CR(kpos) = sum(w .* SCR);
        kpos = mod(kpos, H) + 1;
    end

    if fbest < prev
        ppc = ppc + 1;
        npc = 0;
    else
        npc = npc + 1;
        ppc = 0;
    end
    prev = fbest;
    if ppc > 0
        ps = max(0.15, 0.6 - min(0.45, ppc * rcpp));
    else
        ps = min(0.95, 0.6 + min(0.35, npc * rcpp));
    end

    vt = max(10, round(vtb * NP / NP_init));
    if npc >= vt && NP > NP_min && fe < MaxFEs
        nvortex = nvortex + 1;
        npc = 0;
        ps = 0.6;
        nr = max(1, round(0.20 * NP));
        [~, wi] = sort(fit, 'descend');
        wi = wi(1:nr);
        for q = 1:nr
            if fe >= MaxFEs
                break
            end
            rv = rand;
            if rv < 0.40
                xn = xbest + randn(1, D) .* (s * R * 0.20);
            elseif rv < 0.70 && ~isempty(A)
                xn = A(randi(size(A, 1)), :) + s * randn(1, D) .* R * 0.15;
            else
                xn = LB + rand(1, D) .* R;
            end
            xn = min(max(xn, LB), UB);
            fn = evaluate(xn);
            pop(wi(q), :) = xn;
            fit(wi(q)) = fn;
            if fn < fbest
                fbest = fn;
                xbest = xn;
            end
        end
    end

    if size(A, 1) > A_max
        A = A(randperm(size(A, 1), A_max), :);
    end
end

curve = curve(1:fe);
info = struct('FEs', fe, 'iterations', iter, 'vortexEvents', nvortex, 'finalPopulation', NP);

    function f = evaluate(x)
        f = fobj(x);
        if ~isscalar(f) || ~isreal(f) || isnan(f)
            f = inf;
        end
        fe = fe + 1;
        if f < fcur
            fcur = f;
        end
        curve(fe) = fcur;
    end
end

function v = repair(v, x, lu)
lo = v < lu(1, :);
hi = v > lu(2, :);
v(lo) = 0.5 * (x(lo) + lu(1, lo));
v(hi) = 0.5 * (x(hi) + lu(2, hi));
end

function L = levy(b)
num = gamma(1 + b) * sin(pi * b / 2);
den = gamma((1 + b) / 2) * b * 2 ^ ((b - 1) / 2);
sg = (num / den) ^ (1 / b);
L = randn * sg / (abs(randn) ^ (1 / b) + eps);
end

function idx = pick(N, ex, exl)
for k = 1:2000
    idx = randi(N);
    if idx == ex || any(idx == exl)
        continue
    end
    return
end
idx = 1;
end
