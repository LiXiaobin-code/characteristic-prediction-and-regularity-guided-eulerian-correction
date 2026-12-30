function stats = cyclide_metrics(folder)
% Integrate the stored traces and cell masks on the original triangle mesh.
root=fullfile(fileparts(fileparts(mfilename('fullpath'))),'Cyclide');
if nargin==0, folder=fullfile(root,'computed'); end
load(fullfile(root,'mesh','surface.mat'),'p','t')
A=.5*vecnorm(cross(p(t(:,2),:)-p(t(:,1),:),p(t(:,3),:)-p(t(:,1),:),2),2,2);
area=sum(A);
M0=initial_mass;
epsilon=[1e-2 1e-5 1e-10 0];
rows=zeros(16,10);
for k=1:numel(epsilon)
    for j=1:4
        [q,owner,work]=cyclide_frame(folder,t,k,j);
        mass=A'*mean(q,2);
        dg=100*sum(A(owner==4))/area;
        fv=100*sum(A(owner==5))/area;
        patch=100*sum(A(work))/area;
        rows(4*(k-1)+j,:)=[epsilon(k) j 130*j mass mass-M0 ...
            100*(mass-M0)/M0 dg fv dg+fv patch];
    end
end
stats=array2table(rows,'VariableNames',{'viscosity','time','step','mass', ...
    'mass_change','relative_change_pct','DG_pct','FV_pct','detected_pct','work_pct'});
end
