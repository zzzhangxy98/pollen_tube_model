function [params_base, genotypes] = setup_parameters(fig_type)
% SETUP_PARAMETERS - Initialize all simulation parameters
%
% Inputs:
%   fig_type - (Optional) 'fig5', 'fig6' or 'default'
%
% Outputs:
%   params_base - Structure containing base parameters
%   genotypes   - Array of genotype structures

if nargin > 0
    validatestring(fig_type, {'fig5','fig6','default'});
end

%% Base parameters
params_base = struct();

% Environmental parameters
params_base.y_boundary = 200;
params_base.stigma_length = 500;
params_base.diffusion_tau = 2.5;

% Motion parameters
params_base.v_min = 80;
params_base.v_add_LTH = 120;
params_base.k_decay = 0.01;
params_base.W = 10;
params_base.k_turn_1 = 3.4*pi;          % PRK1-containing guidance-complex branch
params_base.k_turn_6 = 2.3;             % PRK6 direct branch; jointly calibrated with k_turn_1

% Receptor and ligand parameters
params_base.R24_total = 1.0;
params_base.P1_total = 1.0;
params_base.P5_activity = 1.0;          % Normalized PRK5 availability in C_STH
params_base.P6_activity = 1.0;          % Normalized PRK6 availability in both turning branches
params_base.L_signal = 1.0;

% Reaction rate constants
params_base.k_form_L = 10;
params_base.k_diss_L = 1;
params_base.k_upg = 25;
params_base.k_down = 2;
params_base.k_form_A = 18;
params_base.k_diss_A = 1;
params_base.k_hijack = 2;
params_base.k_diff = 3.0;

% Hill equation parameters
params_base.J_lth = 0.2;
params_base.J_sth = 0.4;
params_base.n_v = 2;

% Termination condition
params_base.arrival_distance = 20;

% Maximum additional STH4-dependent speed (micrometres per hour).
params_base.v_add_STH = 880;

%% Genotype definitions
genotypes(1).name = 'Wild Type (WT)';
genotypes(1).params = params_base;
genotypes(1).params.S_signal_max = 1.0;
genotypes(1).color = 'b';

genotypes(2).name = 'sth mutant';
genotypes(2).params = params_base;
genotypes(2).params.S_signal_max = 0;
genotypes(2).color = 'r';

genotypes(3).name = 'prk1 mutant';
genotypes(3).params = params_base;
genotypes(3).params.S_signal_max = 1.0;
genotypes(3).params.P1_total = 0;
genotypes(3).color = [0.49 0.18 0.56];

genotypes(4).name = 'prk5 mutant';
genotypes(4).params = params_base;
genotypes(4).params.S_signal_max = 1.0;
genotypes(4).params.P5_activity = 0;
genotypes(4).color = [0.93 0.69 0.13];

genotypes(5).name = 'prk6 mutant';
genotypes(5).params = params_base;
genotypes(5).params.S_signal_max = 1.0;
genotypes(5).params.P6_activity = 0;
genotypes(5).color = [0.20 0.55 0.35];

end
