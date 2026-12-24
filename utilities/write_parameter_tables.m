function write_parameter_tables(root_dir)
% WRITE_PARAMETER_TABLES Export code-derived parameter and genotype tables.

if nargin < 1, root_dir = setup_paths(); end
[p5,g] = setup_parameters('fig5');
[p6,~] = setup_parameters('fig6');
names = fieldnames(p5);
keep = false(size(names));
v5 = nan(size(names)); v6 = nan(size(names));
category = cell(size(names));
for i=1:numel(names)
    a=p5.(names{i}); b=p6.(names{i});
    if isnumeric(a) && isscalar(a) && isnumeric(b) && isscalar(b)
        keep(i)=true; v5(i)=a; v6(i)=b; category{i}=classify(names{i});
    end
end
T=table(category(keep),names(keep),v5(keep),v6(keep), ...
    'VariableNames',{'category','parameter','figure5_value','figure6_value'});
writetable(T,fullfile(root_dir,'outputs','tables','model_parameters.csv'));

genotype={g.name}';
S_signal_max=arrayfun(@(x)x.params.S_signal_max,g)';
P1_total=arrayfun(@(x)x.params.P1_total,g)';
P5_activity=arrayfun(@(x)x.params.P5_activity,g)';
P6_activity=arrayfun(@(x)x.params.P6_activity,g)';
G=table(genotype,S_signal_max,P1_total,P5_activity,P6_activity);
writetable(G,fullfile(root_dir,'outputs','tables','genotype_switches.csv'));

[cfg,delays,HAE,idx] = main_figure_config('fig6');
ovules = make_ovules(cfg.mat_times,'sigma',cfg.param_overrides.sigma);
O=table(numel(ovules),ovules(1).pos(1),ovules(2).pos(1)-ovules(1).pos(1), ...
    ovules(1).pos(2),ovules(1).A_peak,ovules(1).sigma,ovules(1).shape_factor,p5.arrival_distance, ...
    'VariableNames',{'number_of_ovules','x_start_um','x_spacing_um', ...
    'y_position_um','A_peak','sigma_um','shape_factor','capture_radius_um'});
writetable(O,fullfile(root_dir,'outputs','tables','ovule_parameters.csv'));

times = repmat(cfg.mat_times(:),1,numel(HAE));
times(1:4,:) = repmat(reshape(delays(idx),1,[]),4,1);
positions = vertcat(ovules.pos);
T = array2table([(1:numel(ovules))',positions,times,cfg.mat_times(:)], ...
    'VariableNames',{'ovule','x_um','y_um','Fig5_24HAE_h','Fig5_36HAE_h', ...
    'Fig5_42HAE_h','Fig6_WT_sth4_24HAE_h'});
writetable(T,fullfile(root_dir,'outputs','tables','ovule_maturation_times.csv'));
end

function c=classify(name)
if any(strcmp(name,{'y_boundary','stigma_length','diffusion_tau'}))
    c='environment';
elseif startsWith(name,'v_') || any(strcmp(name,{'k_decay','W','k_turn_1','k_turn_6'}))
    c='motion';
elseif any(strcmp(name,{'R24_total','P1_total','P5_activity','P6_activity','L_signal'}))
    c='receptor_or_ligand';
elseif startsWith(name,'J_') || strcmp(name,'n_v')
    c='hill_kinetics';
elseif strcmp(name,'arrival_distance')
    c='event';
else
    c='reaction_kinetics';
end
end
