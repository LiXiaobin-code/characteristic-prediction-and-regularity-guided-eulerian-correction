function [u,cuts] = shu_profile(theta)
% Jiang and Shu (1996), Section 8.1, Example 1, on the unit circle.
% theta and cuts are in radians. The normalized coordinate is x.
theta = mod(theta,2*pi);
x = theta/(2*pi);
y = 2*x;                         % The paper's coordinate is xi = y - 1.
u = zeros(size(theta));
cuts = pi*[.2 .4 .6 .8 1 1.1 1.2 1.4 1.405 1.595 1.6];

% Gaussian and semiellipse, with the original three-point weights.
beta = log(2)/(36*.005^2);
g = theta>=cuts(1) & theta<=cuts(2);
e = theta>=cuts(8) & theta<=cuts(11);
w = [1 4 1]/6;
for j = -1:1
    u(g) = u(g) + w(j+2)*exp(-beta*(y(g)-.3-j*.005).^2);
    u(e) = u(e) + w(j+2)*sqrt(max(0,1-100*(y(e)-1.5-j*.005).^2));
end

% The square includes both endpoints. The triangle vanishes at its ends.
u(theta>=cuts(3) & theta<=cuts(4)) = 1;
tri = theta>cuts(5) & theta<cuts(7);
u(tri) = max(0,1-20*abs(x(tri)-.55));
end
