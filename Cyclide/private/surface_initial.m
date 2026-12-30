function u=surface_initial(p,kind)
    b=1.9; c=sqrt(4-b^2); X=2*p(:,1)-c; Y=b*p(:,2);
    th=mod(atan2(-Y,X),2*pi)/pi;
    ph=mod(atan2(-b*p(:,3),b^2-hypot(X,Y)),2*pi)/pi;
    u=double(ph>=.9 & ph<=1.1 & ((th>=.65 & th<=.85) | ...
        (th>=1.15 & th<=1.35) | th>=1.96 | th==0));
end
