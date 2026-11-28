% Main script to benchmark RDSE-DD for problems constrained on spheres.

problems_names = {"AKIVA", "ALLINITU", "ARGLINA", "ARGLINB", "ARGLINC", "ARGTRIGLS", "BA-L1LS", "BA-L1SPLS", "BARD", "BEALE", "BENNETT5LS", "BIGGS6", "BOX3", "BOXBODLS", "BRKMCC", "BROWNAL", "BROWNBS", "BROWNDEN", "CERI651ALS", "CERI651BLS", "CERI651CLS", "CERI651DLS", "CERI651ELS", "CHNROSNB", "CHNRSNBM", "CHWIRUT1LS", "CHWIRUT2LS", "CLIFF", "CLUSTERLS", "COATING", "COOLHANSLS", "CUBE", "DANIWOODLS", "DANWOODLS", "DENSCHNA", "DENSCHNB", "DENSCHNC", "DENSCHND", "DENSCHNE", "DENSCHNF", "DEVGLA1", "DEVGLA2", "DIAMON2DLS", "DIAMON3DLS", "DIXMAANA1", "DJTL", "DMN15102LS", "DMN15103LS", "DMN15332LS", "DMN15333LS", "DMN37142LS", "DMN37143LS", "ECKERLE4LS", "EGGCRATE", "ELATVIDU", "ENGVAL2", "ENSOLS", "ERRINROS", "ERRINRSM", "EXP2", "EXPFIT", "FBRAIN3LS", "GAUSS1LS", "GAUSS2LS", "GAUSS3LS", "GAUSSIAN", "GBRAINLS", "GROWTHLS", "GULF", "HAHN1LS", "HAIRY", "HATFLDD", "HATFLDE", "HATFLDFL", "HATFLDFLS", "HATFLDGLS", "HEART6LS", "HEART8LS", "HELIX", "HIELOW", "HILBERTA", "HILBERTB", "HIMMELBB", "HIMMELBCLS", "HIMMELBF", "HIMMELBG", "HIMMELBH", "HUMPS", "HYDC20LS", "HYDCAR6LS", "JENSMP", "JUDGE", "KIRBY2LS", "KOWOSB", "LANCZOS1LS", "LANCZOS2LS", "LANCZOS3LS", "LOGHAIRY", "LRA9A", "LRIJCNN1", "LSC1LS", "LSC2LS", "LUKSAN11LS", "LUKSAN12LS", "LUKSAN13LS", "LUKSAN14LS", "LUKSAN15LS", "LUKSAN16LS", "LUKSAN17LS", "LUKSAN21LS", "LUKSAN22LS", "MANCINO", "MARATOSB", "METHANB8LS", "METHANL8LS", "MEXHAT", "MEYER3", "MGH09LS", "MGH10LS", "MGH10SLS", "MGH17LS", "MGH17SLS", "MISRA1ALS", "MISRA1BLS", "MISRA1CLS", "MISRA1DLS", "NELSONLS", "OSBORNEA", "OSBORNEB", "PALMER1C", "PALMER1D", "PALMER2C", "PALMER3C", "PALMER4C", "PALMER5C", "PALMER5D", "PALMER6C", "PALMER7C", "PALMER8C", "PARKCH", "PENALTY2", "PENALTY3", "POWELLBSLS", "POWELLSQLS", "POWERSUM", "PRICE3", "PRICE4", "QING", "RAT42LS", "RAT43LS", "RECIPELS", "ROSENBR", "ROSENBRTU", "ROSZMAN1LS", "S308", "SENSORS", "SINEVAL", "SISSER", "SISSER2", "SNAIL", "SPIN2LS", "SSI", "STRATEC", "STREG", "STRTCHDV", "TESTQUAD", "THURBERLS", "TOINTGOR", "TOINTPSP", "TOINTQOR", "TRIGON1", "TRIGON2", "VANDANMSLS", "VARDIM", "VESUVIALS", "VESUVIOLS", "VESUVIOULS", "VIBRBEAM", "WATSON", "WAYSEA1", "WAYSEA2", "YATP2LS", "YFITU", "ZANGWIL2"};

for i = 1:length(problems_names)
    problem_name = problems_names{i};
    fprintf("%s...", problem_name);

    % 1. Load the CUTEst problem
    pb = macup(problem_name);
    x0 = pb.x0;
    n = length(x0);

    % 2. Open the log file
    log_file = sprintf("/home/benasach/.julia/dev/ConstrainedDFO/benchmark/logs/feasible_spheres/rdse-dd/%s.log", problem_name);
    fid = fopen(log_file, "w");

    % 3. Set up the problem
    M = spherefactory(n);

    problem.num              = 1;
    problem.n                = n;
    problem.p                = 1;
    problem.k                = 1;
    problem.tspacedim        = n;
    problem.M                = M;
    problem.alpha_epsilon_ls = 1e-4;
    problem.cost             = @(X) objective_wrapper(pb.objective, X, fid);

    if norm(x0) > 0
        Xstart = x0 / norm(x0);
    else
        Xstart = [1; zeros(n-1, 1)];
    end
    problem.xstart = Xstart;

    [res, fbest] = linesearchextnstrick(problem, 200); % I modified the linesearchextns script so max_evals = 1000 * (problem.tspacedim + 1).

    fclose(fid);
    decup(problem_name);

    fprintf(" done.\n");
end

function f = objective_wrapper(objective, X, fid)
    f = objective(X);
    h = norm(X) ^ 2 - 1;
    fprintf(fid, "%.15g   %.15g\n", f, h);
end