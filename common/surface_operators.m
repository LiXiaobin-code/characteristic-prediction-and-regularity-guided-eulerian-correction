function m=surface_operators(m,root)
% Construct the three screening factors and all four Laplace-Beltrami rows.
% The intermediate orders in the curvature search are evaluated on demand.
folder=fullfile(root,'operators');
if ~isfolder(folder), mkdir(folder), end
orders=[.1 4 4.1];
files=fullfile(folder,{'low.bin','high.bin','tail.bin'});
tableFile=fullfile(folder,'weights.mat');
p=m.p; ids=m.cache.idx; fd=m.fd; alpha=m.cache.alpha; nu=m.nuLib;
if isfile(tableFile)
    D=load(tableFile);
    assert(isequal(D.p,p) && isequal(D.ids,ids) && isequal(D.fd,fd) && ...
        isequal(D.nu,nu) && D.alpha==alpha,'Incompatible surface operator cache.')
    weights=D.weights; base=D.base; db=D.db; dr=D.dr;
else
    assert(~isempty(which('mp')),'Advanpix is needed for ill-conditioned local systems.')
    file=zeros(1,3);
    for j=1:3
        file(j)=fopen(files{j},'wb','ieee-le');
        assert(file(j)>0,'Cannot write %s.',files{j})
    end
    cleanup=onCleanup(@() arrayfun(@fclose,file));
    weights=zeros(m.N,m.k,numel(nu)); base=zeros(m.N,3);
    db=zeros(m.N,1); dr=db;
    for i=1:m.N
        [Q,B,R]=norm_factors(p(ids(i,:),:),alpha,orders);
        base(i,:)=vecnorm(Q(1:40,:),2,1);
        db(i)=diff(B); dr(i)=diff(R);
        for j=1:3
            assert(fwrite(file(j),Q(:,j),'double')==820)
        end
        for j=1:numel(nu)
            row=surface_weights(m,i,fd(i,:),nu(j));
            assert(~isempty(row),'Rejected Laplacian row %d, nu=%g.',i,nu(j))
            weights(i,:,j)=row';
        end
        if mod(i,1000)==0, fprintf('Surface operators  %d/%d\n',i,m.N), end
    end
    clear cleanup
    assert(all(dr>0) && all(isfinite(weights),'all'))
    save(tableFile,'p','ids','fd','alpha','nu','weights','base','db','dr','-v7.3')
end
m.W=weights;
m.cache.anchor=base; m.cache.db=db; m.cache.dr=dr;
for j=1:3
    info=dir(files{j});
    assert(~isempty(info) && info.bytes==8*820*m.N,'Incomplete norm factor file.')
    m.cache.map{j}=memmapfile(files{j},'Format',{'double',[820 m.N],'H'},'Repeat',1);
end
end
