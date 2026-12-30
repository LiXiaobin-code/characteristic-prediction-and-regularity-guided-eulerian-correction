function uRef=read_cyclide_reference(file,p,time)
% Either one column per snapshot on the mesh, or a periodic tensor grid.
if ~isfile(file)
    error('CPEC:ReferenceMissing', ...
        'Missing AP-cp-WENO reference file: %s.',file)
end
D=load(file);
assert(isfield(D,'time') && isvector(D.time),'Missing reference time vector.')
stamps=double(D.time(:));
assert(all(isfinite(stamps)) && numel(unique(stamps))==numel(stamps), ...
    'Reference times must be finite and distinct.')
[ok,idx]=ismember(time,stamps);
assert(all(ok),'The reference must include t = 1, 2, 3 and 4.')
if isfield(D,'uRef')
    assert(isequal(size(D.uRef),[size(p,1) numel(stamps)]), ...
        'uRef must have one row per vertex and one column per reference time.')
    uRef=double(D.uRef(:,idx));
else
    assert(all(isfield(D,{'Q','theta','phi'})), ...
        'Provide uRef on the mesh or Q, theta and phi on the reference grid.')
    th=double(D.theta(:)); ph=double(D.phi(:));
    assert(all(diff(th)>0) && all(diff(ph)>0) && ...
        max(abs([th(1) ph(1) th(end)-2*pi ph(end)-2*pi]))<1e-12, ...
        'Both grid axes must increase from zero to 2*pi, including the endpoints.')
    assert(isequal(size(D.Q),[numel(th) numel(ph) numel(stamps)]), ...
        'The array dimensions of Q must be theta, phi and time.')
    % The AP-cp-WENO grid uses positive y for 0 < theta < pi.
    a=2; b=1.9; c=sqrt(a^2-b^2);
    X=a*p(:,1)-c; Y=b*p(:,2);
    theta=mod(atan2(Y,X),2*pi);
    phi=mod(atan2(-b*p(:,3),b^2-hypot(X,Y)),2*pi);
    uRef=zeros(size(p,1),numel(time));
    for j=1:numel(time)
        F=griddedInterpolant({th,ph},double(D.Q(:,:,idx(j))),'linear','none');
        uRef(:,j)=F(theta,phi);
    end
end
assert(isreal(uRef) && all(isfinite(uRef),'all'),'Invalid reference values.')
end
