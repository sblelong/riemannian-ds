% 1. Load the problem from CUTEst
p = macup('AKIVA');
x0 = p.x0;
n = length(x0);

% 2. Build the problem structure
M = spherefactory(n);

function f = objective_wrapper(objective, X, fid)
    f = objective(X);
    h = norm(X) ^ 2 - 1;
    fprintf(fid, "%.6e   %.6e\n", f, h);
end

log_file_path = "/home/benasach/.julia/dev/ConstrainedDFO/benchmark/logs/feasible_spheres/rdse-dd/AKIVA.log";
fid = fopen(log_file_path, "w");

problem.num              = 1;
problem.n                = n;
problem.p                = 1;
problem.k                = 1;
problem.tspacedim        = n;
problem.M                = M;
problem.alpha_epsilon_ls = 1e-4;
problem.cost             = @(X) objective_wrapper(p.objective, X, fid);

% 3. Initial guess: x0/norm(x0) if x0 != 0.
if norm(x0) > 0
    Xstart = x0 / norm(x0);
else
    Xstart = [1; zeros(n-1, 1)];
end
problem.xstart = Xstart;

% 4. Try to run the solver
[Xs, fvals] = linesearchextnstrick(problem, 1000);

fclose(fid);

% 5. Print results
% fprintf('\n--- Results ---\n');
% fprintf('Final point:           [%.6f, %.6f]\n', Xs(1), Xs(2));
% fprintf('Final function value:  %.6f\n', fvals(end));
% fprintf('||Xs|| (should be 1): %.6f\n', norm(Xs));

% 6. Cleanup
decup('AKIVA');