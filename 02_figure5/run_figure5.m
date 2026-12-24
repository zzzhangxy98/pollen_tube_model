function out = run_figure5(root_dir)
% RUN_FIGURE5 Reproduce Figure 5B and 5E-G across nine maturation settings.
if nargin<1, root_dir=setup_paths(); end

[cfg,delays,HAE,idx] = main_figure_config('fig5');
n = numel(delays);
runs = cell(n,1);
factor = nan(n,1); target = nan(n,1); arrived = false(n,1);
final_time = nan(n,1); final_x_um = nan(n,1); final_y_um = nan(n,1);
peak_abs_delta_CLURE = nan(n,1);

fprintf('\n[Figure 5] Running %d apical activation times...\n',n);
for i=1:n
    cfg.mat_times(1:4)=delays(i);
    runs{i}=run_condition(cfg);
    r=runs{i};
    exit_idx=find(r.y(:,1)>=r.params_used.stigma_length,1);
    assert(~isempty(exit_idx),'Tube did not exit the stigma in scenario %d.',i);
    % Interpolate the time at which the tip crosses the stigma boundary.
    ix=exit_idx-1:exit_idx;
    t_exit=interp1(r.y(ix,1),r.t(ix),r.params_used.stigma_length);
    tau=r.params_used.diffusion_tau;
    % Ratio of single-source amplitudes at the stigma boundary.
    factor(i)=expm1((delays(i)-t_exit)/tau)/expm1((r.ovules(5).t_mature-t_exit)/tau);
    arrived(i)=~isempty(r.te);
    target(i)=target_index(r);
    final_time(i)=r.t(end); final_x_um(i)=r.y(end,1); final_y_um(i)=r.y(end,2);
    peak_abs_delta_CLURE(i)=max(abs(r.y(:,6)-r.y(:,7)));
    fprintf('  onset %.4f h -> fraction %.3f, ovule %g\n', ...
        delays(i),factor(i),target(i));
end

assert(all(arrived),'All nine Figure 5 scenarios must be captured.');
assert(all(isfinite(factor) & factor>=0),'All maturity fractions must be finite and non-negative.');
assert(all(diff(factor)<0),'Maturity fractions must decrease with later onset.');
assert(isequal(target(idx),[5;4;3]),'Check the Figure 5E capture sequence.');

scenario=(1:n)'; t_phase2=delays';
summary=table(scenario,t_phase2,factor,arrived,target,final_time, ...
    final_x_um,final_y_um,peak_abs_delta_CLURE);
writetable(summary,fullfile(root_dir,'outputs','tables','Figure5_maturation_summary.csv'));
save(fullfile(root_dir,'outputs','data','Figure5_maturation_results.mat'), ...
    'runs','delays','factor','target','summary','-v7.3');
for i=1:n
    result=runs{i}; t_phase2=delays(i); factor_val=factor(i); scenario_index=i; %#ok<NASGU>
    save(fullfile(root_dir,'outputs','data',sprintf('Figure5_scenario_%02d.mat',i)), ...
        'result','t_phase2','factor_val','scenario_index','-v7');
end

% Explicit mapping used by the manuscript trajectory panel.
t_phase2=reshape(delays(idx),[],1);
ovule_index=target(idx);
mapping=table(HAE,t_phase2,factor(idx),ovule_index, ...
    'VariableNames',{'HAE_hours','t_phase2_hours','maturity_fraction','ovule_index'});
writetable(mapping,fullfile(root_dir,'outputs','tables','Figure5_HAE_mapping.csv'));

for panel = 'BFG'
    plot_complex_panel(root_dir,panel,runs,factor,idx(HAE==24));
end
plot_trajectory_panel(root_dir,'Figure5E',runs(idx));

out=struct('runs',{runs},'delays',delays,'factor',factor,'target',target,'summary',summary);
fprintf('[Figure 5] PASS: maturity fractions %s\n', ...
    strtrim(sprintf('%.2f ',factor)));
end

function idx=target_index(r)
if isempty(r.te), idx=NaN; return; end
d=arrayfun(@(o)hypot(r.y(end,1)-o.pos(1),r.y(end,2)-o.pos(2)),r.ovules);
[~,idx]=min(d);
end
