function root = setup_paths
% Run once from the repository root. Each example has its own private functions.
root = fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'Circle'),fullfile(root,'Ellipse'), ...
    fullfile(root,'Cap'),fullfile(root,'Cyclide'), ...
    fullfile(root,'common'),fullfile(root,'plots'))
end
