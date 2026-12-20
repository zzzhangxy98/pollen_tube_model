function root = setup_paths()
% SETUP_PATHS Initialize this package and prepare writable output folders.
% The two sensitivity designs are read from data/inputs/.

root = fileparts(mfilename('fullpath'));
if ~strcmp(version('-release'), '2022b')
    warning('PollenTube:Release', ...
        'Tested with MATLAB R2022b. Other releases may differ.');
end
folders = {'01_model','02_figure5','03_figure6','04_supplementary', ...
    '05_additional_analyses','utilities'};
addpath(root);
for i = 1:numel(folders)
    addpath(fullfile(root, folders{i}));
end
for name = {'run_condition','setup_parameters','main_figure_config','ode15s_tight', ...
        'final_bio_ode_v8_multisource_v5', ...
        'get_signal_field_v7','make_ovules','stop_at_ovule_event'}
    assert(strcmp(which(name{1}), fullfile(root, '01_model', [name{1} '.m'])), ...
        'A different copy of %s is active. Set the current folder to this package.', name{1});
end
outdirs = {'data','figures','tables','movies', ...
    fullfile('supplementary','data'),fullfile('supplementary','figures'), ...
    fullfile('supplementary','validation'), ...
    fullfile('additional','steady_states'),fullfile('additional','reachability')};
for i = 1:numel(outdirs)
    p = fullfile(root, 'outputs', outdirs{i});
    if ~exist(p, 'dir'), mkdir(p); end
end
end
