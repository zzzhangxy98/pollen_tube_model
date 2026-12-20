function run_all()
% RUN_ALL Simulate the model and export the figures, tables and Movie S2.
root = setup_paths();
assert(~isempty(ver('stats')) && license('test','Statistics_Toolbox'), ...
    'Figure S12 requires Statistics and Machine Learning Toolbox.');
write_parameter_tables(root);
f5 = run_figure5(root);
[wt,sth] = run_figure6(root);
shared = f5.runs{7};
assert(isequal(shared.t,wt.t) && isequal(shared.y,wt.y) && ...
    isequaln(shared.te,wt.te) && isequal(wt.ovules,sth.ovules), ...
    'Check the shared 36 HAE field and WT trajectory in Figures 5E and 6B.');
frames = imfinfo(fullfile(root,'outputs','movies','MovieS2_WT_vs_sth.gif'));
assert(numel(frames)==60,'Expected 60 frames in Movie S2.');
run_supplementary_analyses();
fprintf('All figures, tables and Movie S2 are in %s.\n',fullfile(root,'outputs'));
end
