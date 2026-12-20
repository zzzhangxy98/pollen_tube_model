function run_steady_states()
% RUN_STEADY_STATES  Physical roots and local stability of the fixed-input core.
%
% The steady-state equations reduce to one quadratic in C_STH. At every
% sampled (S,A) point we enumerate both algebraic roots, retain only roots in
% the physical receptor-pool domain, and check the Jacobian eigenvalues.

root = setup_paths();
this_dir = fullfile(root, 'outputs', 'additional', 'steady_states');
[~, geno] = setup_parameters('fig6');
p = geno(1).params;
L = p.L_signal;

S_grid = linspace(0, 1, 31);
A_grid = linspace(0, 3, 41);
nS = numel(S_grid);
nA = numel(A_grid);

N_PHYS = zeros(nS, nA);
MAX_RE_EIG = nan(nS, nA);
C_LTH_STAR = nan(nS, nA);
C_STH_STAR = nan(nS, nA);
C_LURE1_STAR = nan(nS, nA);

for iS = 1:nS
    for iA = 1:nA
        S = S_grid(iS);
        A = A_grid(iA);
        Z = physical_steady_states(S, A, L, p);
        N_PHYS(iS, iA) = size(Z, 2);
        if size(Z, 2) == 1
            z = Z(:, 1);
            J = fd_jac(@(x) reduced_core_rhs(x, L, S, A, p), z);
            MAX_RE_EIG(iS, iA) = max(real(eig(J)));
            C_LTH_STAR(iS, iA) = z(1);
            C_STH_STAR(iS, iA) = z(2);
            C_LURE1_STAR(iS, iA) = z(3);
        end
    end
end

all_unique = all(N_PHYS(:) == 1);
all_stable = all(MAX_RE_EIG(:) < 0 & isfinite(MAX_RE_EIG(:)));

fprintf('Full-grid frozen-core audit: %d x %d = %d points\n', nS, nA, nS*nA);
fprintf('Exactly one physical steady state: %d/%d points\n', ...
        sum(N_PHYS(:) == 1), numel(N_PHYS));
fprintf('Stable unique state: %d/%d points\n', ...
        sum(MAX_RE_EIG(:) < 0), numel(MAX_RE_EIG));
fprintf('Largest max Re(eig) over grid: %.6g\n', max(MAX_RE_EIG(:)));
assert(all_unique, 'At least one grid point does not have exactly one physical root.');
assert(all_stable, 'At least one unique physical root is not linearly stable.');
fprintf('Each sampled input pair has one locally stable physical steady state.\n');

[AA, SS] = meshgrid(A_grid, S_grid);
audit = table(SS(:), AA(:), N_PHYS(:), MAX_RE_EIG(:), ...
              C_LTH_STAR(:), C_STH_STAR(:), C_LURE1_STAR(:), ...
              'VariableNames', {'S','A','n_physical_roots','max_real_eig', ...
                                'C_LTH','C_STH','C_LURE1'});
writetable(audit, fullfile(this_dir, 'steady_state_grid.csv'));
save(fullfile(this_dir, 'steady_state_grid.mat'), ...
     'S_grid', 'A_grid', 'N_PHYS', 'MAX_RE_EIG', ...
     'C_LTH_STAR', 'C_STH_STAR', 'C_LURE1_STAR');
end

function Z = physical_steady_states(S, A, L, p)
    alpha = p.k_form_L * L;
    delta = p.k_diss_L;
    u = p.k_upg * S * p.P5_activity;
    d = p.k_down;
    h = p.k_hijack * A;
    f = p.k_form_A * A;
    q = p.k_diss_A;

    a0 = alpha * p.R24_total / (alpha + delta);
    g = p.P6_activity;
    a1 = (alpha + g*h) / (alpha + delta);
    r0 = q * p.P1_total / (q + g*f);
    r1 = (q + g*h) / (q + g*f);

    if abs(u) < 1e-14
        b_candidates = 0;
    else
        coeff = [u*a1*r1, ...
                -u*(a0*r1 + a1*r0) - (d + g*h), ...
                 u*a0*r0];
        b_candidates = roots(coeff).';
    end

    Z = zeros(3, 0);
    tol = 1e-8;
    for b = b_candidates
        if abs(imag(b)) > tol
            continue;
        end
        b = real(b);
        a = a0 - a1*b;
        r = r0 - r1*b;
        c = 2*(p.P1_total - b - r);
        r24 = p.R24_total - a - b;
        if min([a, b, c, r, r24]) < -tol
            continue;
        end
        z = max(0, [a; b; c]);
        if norm(reduced_core_rhs(z, L, S, A, p), inf) > 1e-6
            continue;
        end
        if isempty(Z) || all(vecnorm(Z - z, 2, 1) > 1e-6)
            Z(:, end+1) = z; %#ok<AGROW>
        end
    end
end

function J = fd_jac(F, z)
    n = numel(z);
    J = zeros(n);
    f0 = F(z);
    h = 1e-6;
    for i = 1:n
        zp = z;
        zp(i) = zp(i) + h;
        J(:, i) = (F(zp) - f0) / h;
    end
end
