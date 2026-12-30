function [B,w]=triangle_rule
r=.470142064105115; s=.101286507323456;
B=[ones(1,3)/3; r*ones(3)+(1-3*r)*eye(3);s*ones(3)+(1-3*s)*eye(3)];
w=[.225;repmat(.132394152788506,3,1);repmat(.125939180544827,3,1)];
w=w/sum(w);
end
