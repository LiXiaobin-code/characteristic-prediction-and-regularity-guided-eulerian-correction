function plot_all(referenceFile)
% Draw the schematic and the figures supported by the local solver output.
root=setup_paths;
circle=fullfile(root,'Circle','computed');
ellipse=fullfile(root,'Ellipse','computed');
cap=fullfile(root,'Cap','computed');
cyclide=fullfile(root,'Cyclide','computed');
if nargin==0, referenceFile=fullfile(root,'Cyclide','reference','APcpWENO.mat'); end

figure1
if ready(circle,{'rbffd_1.mat','rbffd_10.mat','fv_1.mat','fv_10.mat', ...
        'cpec_1.mat','cpec_10.mat'},2,'Circle')
    figure2(circle)
end
if ready(ellipse,{'burgers.mat'},3,'Ellipse')
    figure3(ellipse)
end
if ready(cap,{'step000.mat','step020.mat','step030.mat','step050.mat'},4,'Cap')
    figure4(cap)
end
tags={'1em2','1em5','1em10','0'};
files=cell(4,4);
for k=1:4
    for t=1:4
        files{k,t}=sprintf('eps_%s_t%d.mat',tags{k},t);
    end
end
if ready(cyclide,files([1 4],:),6,'Cyclide')
    figure6(cyclide)
end
if ready(cyclide,files,5,'Cyclide')
    if isfile(referenceFile)
        figure5(cyclide,referenceFile)
    else
        fprintf('Figure 5 skipped. The AP-cp-WENO reference file is missing: %s.\n',referenceFile)
    end
end
end

function ok=ready(folder,files,number,example)
found=isfile(fullfile(folder,files));
ok=all(found,'all');
if ~ok
    first=find(~found,1);
    fprintf('Figure %d skipped. Missing %s. Run run_experiments(''%s'').\n', ...
        number,fullfile(folder,files{first}),example)
end
end
