function run_supplementary_analyses(scope)
% RUN_SUPPLEMENTARY_ANALYSES Compute and plot the supplementary analyses.
% Use 's12' or 's14' for a single figure. The default includes both grids.
if nargin < 1, scope = 'all'; end
scope = validatestring(scope,{'all','s12','s14'});
root = setup_paths();
inputs = fullfile(root,'data','inputs');
data = fullfile(root,'outputs','supplementary','data');
val = fullfile(root,'outputs','supplementary','validation');
if strcmp(scope,'s14')
    paired_positions(data);
    plot_supplementary_figures('s14');
    return
end
assert(~isempty(ver('stats')) && license('test','Statistics_Toolbox'), ...
    'Figure S12 requires Statistics and Machine Learning Toolbox.');
started = tic;
[local_count,base] = local_sensitivity(inputs,data);
fprintf('Local sensitivity: %d runs complete.\n',local_count);
summary = global_sensitivity(inputs,data,val,base);
fprintf('Global sensitivity: %d captured, %d uncaptured, %d failed.\n', ...
    summary.captured,summary.uncaptured,summary.failed);
if strcmp(scope,'s12')
    plot_supplementary_figures('s12');
    return
end

paired_positions(data);
check_field_timescale(val,base.params_used.diffusion_tau);
run_steady_states();
additional = fullfile(root,'outputs','additional');
steady = readtable(fullfile(additional,'steady_states','steady_state_grid.csv'));
assert(height(steady)==1271,'Incomplete steady-state grid.');
steady.C_LURE_avg = steady.C_LURE1/2;
steady.C_LURE1 = [];
writetable(steady,fullfile(data,'steady_states.csv'));
run_reachability_scan();
export_reachability(additional,data);
plot_supplementary_figures();

summary.matlab_release = version('-release');
summary.local_runs = local_count;
summary.s14_pairs = 20;
summary.elapsed_seconds = toc(started);
summary_file = fullfile(data,'summary.json');
fid = fopen(summary_file,'w');
assert(fid >= 0,'Cannot write %s.',summary_file);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(summary));
fprintf('Supplementary analyses completed in %.1f s.\n',summary.elapsed_seconds);
end

function [count,base] = local_sensitivity(inputs,data)
design = load(fullfile(inputs,'local_design.mat'));
sweep_params = design.sweep_params;
pert_frac = design.pert_frac;
output_names = design.output_names;
assert(isequal(pert_frac(:)',[-.5 -.25 -.1 .1 .25 .5]));
wt = main_figure_config('fig6');
base = run_condition(wt);
out0 = compute_outputs(base);
np = numel(sweep_params);
nf = numel(pert_frac);
nout = numel(output_names);
OUT = nan(np,nf,nout);
effective = zeros(np,nf);
requested = effective;
local_runs = cell(np,nf);
pass = false(np,nf);
count = np*nf;
rows = cell(count,4+nout);
for i = 1:np
    name = sweep_params{i};
    baseline = parameter_values(base,name);
    for j = 1:nf
        requested(i,j) = baseline(1)*(1+pert_frac(j));
        cfg = wt;
        cfg.param_overrides.(name) = requested(i,j);
        r = run_condition(cfg);
        [effective(i,j),pass(i,j)] = verify_override(r,name,requested(i,j));
        assert(pass(i,j),'Override failed for %s.',name);
        assert_complete(r);
        local_runs{i,j} = r;
        outputs = compute_outputs(r);
        OUT(i,j,:) = outputs;
        rows((i-1)*nf+j,:) = [{name,pert_frac(j),requested(i,j),effective(i,j)}, ...
            num2cell(outputs)];
    end
end
% Central differences at +/-10% (Figure S12A) and +/-50% (additional data).
S_local = (reshape(OUT(:,4,:),np,nout)-reshape(OUT(:,3,:),np,nout))./(.2*out0);
S_wide = (reshape(OUT(:,6,:),np,nout)-reshape(OUT(:,1,:),np,nout))./out0;
S_local(:,out0==0) = NaN;
S_wide(:,out0==0) = NaN;
names = [{'parameter','pert_frac','requested','effective'},output_names];
writetable(cell2table(rows,'VariableNames',names),fullfile(data,'local_outputs.csv'));
elasticities = [table(sweep_params,'VariableNames',{'parameter'}), ...
    array2table(S_local,'VariableNames',output_names)];
writetable(elasticities,fullfile(data,'local_elasticities.csv'));
save(fullfile(data,'local_results.mat'),'sweep_params','pert_frac','output_names', ...
    'OUT','out0','S_local','S_wide','local_runs','requested','effective','pass','-v7');
end

function summary = global_sensitivity(inputs,data,val,base)
design = load(fullfile(inputs,'global_design.mat'));
P = design.P;
sweep_params = design.sweep_params;
assert(isequal(size(P),[500 22]));
wt = main_figure_config('fig6');
n = size(P,1);
% Each absolute-valued column spans 0.5 to 1.5 times its Figure 6B WT value.
for j = 1:numel(sweep_params)
    name = sweep_params{j};
    baseline = parameter_values(base,name);
    bins = floor(n*log(2*P(:,j)/baseline(1))/log(3));
    assert(isequal(sort(bins),(0:n-1)'), ...
        'The %s sampling strata do not match the Figure 6B WT baseline.',name);
end
effective = nan(size(P));
pass = false(size(P));
global_runs = cell(n,1);
status = strings(n,1);
error_message = strings(n,1);
reach = nan(n,1);
ovIdx = reach;
t_onset = reach;
captured = reach;
% Reuse an existing pool for the independent trajectories, in design order.
use_pool = ~isempty(ver('parallel')) && license('test','Distrib_Computing_Toolbox') ...
    && ~isempty(gcp('nocreate'));
if use_pool
    parfor i = 1:n
        [global_runs{i},error_message(i)] = global_sample(wt,sweep_params,P(i,:));
    end
end
for i = 1:n
    if ~use_pool
        [global_runs{i},error_message(i)] = global_sample(wt,sweep_params,P(i,:));
    end
    r = global_runs{i};
    if isempty(r)
        status(i) = "failed";
        continue
    end
    try
        for j = 1:numel(sweep_params)
            [effective(i,j),pass(i,j)] = verify_override(r,sweep_params{j},P(i,j));
        end
        assert(all(pass(i,:)),'Parameter override failed.');
        assert_complete(r);
        q = compute_outputs(r);
        reach(i) = q(7);
        ovIdx(i) = q(6);
        captured(i) = ~isempty(r.te);
        [tt,~,cc] = extract_clure_series(r);
        t_onset(i) = extract_onset(tt,cc,'threshold_frac',.05);
        status(i) = "complete";
    catch ME
        status(i) = "failed";
        error_message(i) = string(ME.message);
    end
    if mod(i,100)==0, fprintf('Global samples: %d/%d\n',i,n); end
end
sample = (1:n)';
T = [table(sample),array2table(P,'VariableNames',sweep_params'), ...
    table(status,captured,reach,ovIdx,t_onset,error_message)];
writetable(T,fullfile(data,'global_outputs.csv'));
writetable([table(sample),array2table(effective,'VariableNames',sweep_params')], ...
    fullfile(val,'global_effective_parameters.csv'));
valid = status=="complete";
capt = valid & captured==1;
assert(all(valid) && all(pass,'all'), ...
    'Some global samples failed. See global_outputs.csv for details.');
status = cellstr(status);
error_message = cellstr(error_message);
save(fullfile(data,'global_results.mat'),'P','sweep_params','effective','pass', ...
    'global_runs','status','error_message','reach','ovIdx','t_onset','captured','-v7');

% Columns 1 and 2 use every completed run. Columns 3-5 require capture.
Q = [reach,captured,reach,ovIdx,t_onset];
names = {'reach_all','capture_all','reach_captured','ovule_captured','onset_captured'};
rho = nan(numel(sweep_params),numel(names));
N = zeros(1,numel(names));
for k = 1:numel(names)
    if k<=2, mask=valid; else, mask=capt; end
    mask = mask & isfinite(Q(:,k));
    N(k) = sum(mask);
    rho(:,k) = corr(P(mask,:),Q(mask,k),'Type','Spearman');
end
coefficients = [table(sweep_params,'VariableNames',{'parameter'}), ...
    array2table(rho,'VariableNames',names)];
writetable(coefficients,fullfile(data,'global_correlations.csv'));
writetable(table(names',N','VariableNames',{'metric','N'}), ...
    fullfile(data,'global_effective_counts.csv'));
summary = struct('global_runs',n,'captured',sum(capt), ...
    'uncaptured',sum(valid & captured==0),'failed',sum(~valid));
end

function [r,message] = global_sample(cfg,names,values)
r = [];
message = "";
try
    for j = 1:numel(names)
        cfg.param_overrides.(names{j}) = values(j);
    end
    r = run_condition(cfg);
catch ME
    message = string(ME.message);
end
end

function export_reachability(additional,data)
R = load(fullfile(additional,'reachability','scan_sigma_Apeak.mat'));
assert(isequal(size(R.RE),[24 24]) && all(isfinite(R.RE),'all'), ...
    'Incomplete reachability grid.');
[si,aj] = ndgrid(1:numel(R.ax1),1:numel(R.ax2));
sigma = reshape(R.ax1(si),[],1);
A_peak = reshape(R.ax2(aj),[],1);
captured_scan = R.CAP(:);
reach_scan = R.RE(:);
ovule_scan = R.OVI(:);
writetable(table(sigma,A_peak,captured_scan,reach_scan,ovule_scan), ...
    fullfile(data,'sigma_Apeak_reach_scan.csv'));
end

function paired_positions(data)
% Figure S14 varies only the transverse starting position within each group.
ys = linspace(0,20,20)';
ensemble = cell(20,2);
gen = {'WT','sth'};
cfg = main_figure_config('fig6');
cfg.theta0_offset = 0;
for g = 1:2
    cfg.genotype = gen{g};
    for i = 1:20
        cfg.y0 = [0; ys(i); zeros(5,1)];
        ensemble{i,g} = run_condition(cfg);
        assert_complete(ensemble{i,g});
    end
end
save(fullfile(data,'position_ensemble.mat'),'ensemble','ys');
end

function check_field_timescale(val,baseline)
cfg = main_figure_config('fig6');
tau = baseline*[.5;1;1.5];
actual = tau;
field = tau;
for i = 1:numel(tau)
    cfg.param_overrides.diffusion_tau = tau(i);
    r = run_condition(cfg);
    actual(i) = r.params_used.diffusion_tau;
    [field(i),~] = get_signal_field_v7(1200,100,3,r.params_used);
end
writetable(table(tau,actual,field),fullfile(val,'tau_probe.csv'));
assert(isequal(tau,actual) && all(diff(field)<0), ...
    'At fixed time and position, a longer field build-up time should reduce the signal.');
end

function vals = parameter_values(r,name)
if any(strcmp(name,{'sigma','A_peak','shape_factor'}))
    vals = arrayfun(@(o)o.(name),r.ovules);
else
    vals = r.params_used.(name);
end
end

function [effective,pass] = verify_override(r,name,requested)
vals = parameter_values(r,name);
effective = vals(1);
pass = all(abs(vals-requested)<=1e-12*max(1,abs(requested)));
end

function assert_complete(r)
assert(all(isfinite(r.y),'all') && all(isfinite(r.t)));
assert(~isempty(r.te) || abs(r.t(end)-8)<1e-10,'Solver stopped early without capture.');
end

function outs = compute_outputs(r)
t = r.t;
y = r.y;
arrival = NaN;
ovule = NaN;
if ~isempty(r.te)
    arrival = r.te(end);
    distance = arrayfun(@(o)hypot(y(end,1)-o.pos(1),y(end,2)-o.pos(2)),r.ovules);
    [~,ovule] = min(distance);
end
idx = find(y(:,2)>=100,1);
if isempty(idx), crossing=NaN; else, crossing=y(idx,1); end
angular_rate = [0; diff(y(:,3))./max(diff(t),eps)];
peak_turn = rad2deg(max(abs(angular_rate)));
peak_diff = max(abs(y(:,6)-y(:,7)));
ovary = y(:,1)>r.params_used.stigma_length;
if any(ovary), mean_sth=mean(y(ovary,5)); else, mean_sth=0; end
outs = [arrival,crossing,peak_turn,peak_diff,mean_sth,ovule,y(end,1)];
end
