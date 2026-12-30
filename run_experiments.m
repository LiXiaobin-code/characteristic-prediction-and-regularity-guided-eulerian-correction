function run_experiments(example)
% Run one example, or all four in sequence. Build the MEX kernels first.
if nargin==0, example='all'; end
root=setup_paths;
names={'Circle','Ellipse','Cap','Cyclide'};
scripts={{'circle_rbffd','circle_fv','circle_cpec'}, ...
         {'ellipse_rbffd','ellipse_fv','ellipse_cpec','ellipse_profiles'}, ...
         {'cap_cpec'},{'cyclide_cpec'}};
if strcmpi(example,'all')
    cases=1:4;
else
    cases=find(strcmpi(names,example));
    assert(isscalar(cases),'Choose Circle, Ellipse, Cap, Cyclide or all.')
end
for k=cases
    for j=1:numel(scripts{k})
        file=fullfile(root,names{k},[scripts{k}{j} '.m']);
        fprintf('Running %s\n',file)
        run_script(file)
    end
end
end

function run_script(file)
% Release each solver's matrices before starting the next script.
run(file)
end
