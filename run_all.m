function run_all()
% RUN_ALL Simulate the model and export the figures, tables and Movie S2.
root = setup_paths();
assert(~isempty(ver('stats')) && license('test','Statistics_Toolbox'), ...
    'Figure S12 requires Statistics and Machine Learning Toolbox.');
write_parameter_tables(root);
f5 = run_figure5(root);
[wt,sth] = run_figure6(root);
[~,~,hae,idx] = main_figure_config('fig5');
shared = f5.runs{idx(hae==24)};
assert(isequal(shared.t,wt.t) && isequal(shared.y,wt.y) && ...
    isequaln(shared.te,wt.te) && isequal(wt.ovules,sth.ovules), ...
    'Check the shared 24 HAE field and WT trajectory in Figures 5E and 6B.');
frames = imfinfo(fullfile(root,'outputs','movies','MovieS2.gif'));
assert(numel(frames)==119 && all([frames.DelayTime]==8), ...
    'Movie S2 should have 119 frames at 0.08 seconds per frame.');
run_supplementary_analyses();
fprintf('All figures, tables and Movie S2 are in %s.\n',fullfile(root,'outputs'));
end
