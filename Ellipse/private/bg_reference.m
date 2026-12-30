function u = bg_reference(s,t,cfg,order)
% Solve viscous Burgers in true arc length by Cole-Hopf quadrature.
g = cfg;
c.ellipse_a = 2; c.ellipse_b = 1;
c.mean_u = 1; c.amplitude = 0.3; c.diffusion_epsilon = cfg.epsilon;
% Periodic Burgers, w0 = A*y. In the translating frame the potential is even.
s = s(:); L = g.L; z = mod(s-c.mean_u*t+L/2,L)-L/2;
a = c.ellipse_a; b = c.ellipse_b; A = c.amplitude; geo = g.geo;
angle = @(r) ppval(geo.to_theta,mod(r,L)*(2*pi/L));
wave = @(r) A*b*sin(angle(r));
if t == 0, u = c.mean_u+wave(z); return; end
turn = pi;
if t*A>1
    turn = acos(-a/sqrt((t*A*b)^2+a^2-b^2));
end
if c.diffusion_epsilon == 0
    knots = linspace(0,turn,2049)'; source = ppval(geo.to_phase,knots)*(L/(2*pi));
    dest = source+t*A*b*sin(knots); absz = abs(z);
    theta = interp1(dest,knots,min(absz,dest(end)),'linear');
    for k = 1:2
        res = ppval(geo.to_phase,theta)*(L/(2*pi))+t*A*b*sin(theta)-absz;
        jac = hypot(a*sin(theta),b*cos(theta))+t*A*b*cos(theta);
        theta = max(0,min(turn,theta-res./max(jac,1e-13)));
    end
    u = c.mean_u+sign(z).*A*b.*sin(theta);
    u(abs(absz-L/2)<16*eps(L)) = c.mean_u; return
end
% Cole-Hopf integral on the unwrapped line. Split at every extremum of
% the action, clip each monotone piece at 48 exponential decay lengths.
if nargin<4, order = 48; end
nu = c.diffusion_epsilon; [quad,w] = bg_reference_gauss(order);
D = sqrt(a^2-b^2);
if D == 0
    pot = @(r) -A*b*a*cos(angle(r));
else
    pot = @(r) potential(angle(r),a,b,A,D);
end
action = @(r) (r-z).^2/(2*t)+pot(r);
span = A*b*t+sqrt(2*t*(2*A*b*L+110*nu));
left = min(z)-span; right = max(z)+span;
periods = (floor(left/L)-1:ceil(right/L)+1)*L;
sTurn = ppval(geo.to_phase,turn)*L/(2*pi);
cuts = unique([left;right;reshape(periods+sTurn,[],1);reshape(periods-sTurn,[],1)]);
cuts = cuts(cuts >= left & cuts <= right);
% Locate all stationary points of J using the monotone intervals of r+t*w0.
bounds = left+zeros(size(z));
for j = 1:numel(cuts)-1
    p = cuts(j); q = cuts(j+1); y0 = p+t*wave(p); y1 = q+t*wave(q);
    active = z >= min(y0,y1) & z <= max(y0,y1);
    val = bounds(:,end);
    if any(active)
        low = p+zeros(nnz(active),1); high = q+zeros(nnz(active),1); target = z(active);
        for it = 1:43
            v = (low+high)/2; below = (v+t*wave(v)<target) == (y1>y0);
            low(below) = v(below); high(~below) = v(~below);
        end
        val(active) = (low+high)/2;
    end
    bounds(:,end+1) = val; %#ok<AGROW>
end
bounds(:,end+1) = right;
J = action(bounds); Jmin = min(J,[],2); cut = Jmin+96*nu;
mass = zeros(size(z)); moment = mass;
for j = 1:size(bounds,2)-1
    lo = bounds(:,j); hi = bounds(:,j+1); use = hi>lo & min(J(:,j:j+1),[],2)<cut;
    if ~any(use), continue; end
    % Retain the well around a near-degenerate minimum without assuming Gaussian curvature.
    l = lo; r = hi; increasing = J(:,j+1)>J(:,j);
    for it = 1:37
        mid = (l+r)/2; below = (action(mid)<cut) == increasing;
        l(below) = mid(below); r(~below) = mid(~below);
    end
    trim = J(:,j)>cut; lo(trim) = (l(trim)+r(trim))/2;
    trim = J(:,j+1)>cut; hi(trim) = (l(trim)+r(trim))/2;
    half = (hi-lo)/2; x = (hi+lo)/2+half.*quad';
    measure = exp(-max(0,action(x)-Jmin)/(2*nu)).*w'.*half;
    measure(~use,:) = 0; mass = mass+sum(measure,2);
    moment = moment+sum(measure.*wave(x),2);
end
assert(all(isfinite(mass)&mass>0),'Cole-Hopf quadrature lost the integral.');
u = c.mean_u+moment./mass;
end
function y = potential(th,a,b,A,D)
v = cos(th); y = -A*b/2*(v.*sqrt(a^2-D^2*v.^2)+(a^2/D)*asin(D*v/a));
end

function [g, w] = bg_reference_gauss(rule)
    beta = (1:rule-1)./sqrt(4*(1:rule-1).^2-1);
    [V, D] = eig(diag(beta, 1)+diag(beta, -1));
    [g, order] = sort(diag(D));
    w = 2*V(1, order).'.^2;
end
