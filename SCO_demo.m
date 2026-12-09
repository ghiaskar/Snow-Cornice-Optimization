clear
close all
rng(1)

D = 10;
MaxFEs = 10000 * D;

shift = linspace(-2.5, 3.5, D);
sphere = @(x) sum((x - shift) .^ 2);
rastrigin = @(x) 10 * numel(x) + sum((x - shift) .^ 2 - 10 * cos(2 * pi * (x - shift)));

[xb1, fb1, c1, info1] = SCO(sphere, -100, 100, D, MaxFEs);
[xb2, fb2, c2, info2] = SCO(rastrigin, -5.12, 5.12, D, MaxFEs);

ok = info1.FEs == MaxFEs && info2.FEs == MaxFEs && numel(c1) == MaxFEs && numel(c2) == MaxFEs ...
    && all(diff(c1) <= 0) && all(diff(c2) <= 0) && c1(end) == fb1 && c2(end) == fb2 ...
    && all(xb1 >= -100 & xb1 <= 100) && all(xb2 >= -5.12 & xb2 <= 5.12);
if ok
    fprintf('Checks passed: budget, bounds and convergence curves are consistent.\n');
else
    warning('SCO:demo', 'Consistency checks failed.');
end

fprintf('Shifted sphere,    D = %d: f = %.4e  (%d FEs, %d iterations)\n', D, fb1, info1.FEs, info1.iterations);
fprintf('Shifted Rastrigin, D = %d: f = %.4e  (%d FEs, %d iterations)\n', D, fb2, info2.FEs, info2.iterations);

figure('Color', 'w', 'Name', 'SCO demo')
semilogy(max(c1, 1e-300), 'LineWidth', 1.2)
hold on
semilogy(max(c2, 1e-300), 'LineWidth', 1.2)
grid on
xlabel('Function evaluations')
ylabel('Best objective value')
legend('Shifted sphere', 'Shifted Rastrigin', 'Location', 'northeast')
title(sprintf('SCO, D = %d', D))
