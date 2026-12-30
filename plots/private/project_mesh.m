function view = project_mesh(p,t,angles,nx,ss)
% Orthographic view. Retain one triangle and its barycentric weights per pixel.
if nargin<5, ss=1; end
a=angles(1); e=angles(2); r=angles(3);
eyeDir=[sind(a)*cosd(e),-cosd(a)*cosd(e),sind(e)];
right=[cosd(a),sind(a),0]; up=cross(eyeDir,right);
R=[cosd(r)*right-sind(r)*up; sind(r)*right+cosd(r)*up; eyeDir]';
v=p*R;
span=max(v)-min(v); ny=round(nx*span(2)/span(1));
scale=ss*min(([nx ny]-6)./span(1:2));
nx=nx*ss; ny=ny*ss;
view.ss=ss;
v(:,1:2)=(v(:,1:2)-.5*(max(v(:,1:2))+min(v(:,1:2))))*scale+([nx ny]+1)/2;
face=zeros(ny,nx,'uint32'); depth=-inf(ny,nx);
u=zeros(ny,nx); w=u;
for i=1:size(t,1)
    A=t(i,1); B=t(i,2); C=t(i,3);
    x=v(A,1); y=v(A,2); z=v(A,3);
    dx=v(B,1)-x; dy=v(B,2)-y; dz=v(B,3)-z;
    ex=v(C,1)-x; ey=v(C,2)-y; ez=v(C,3)-z;
    detJ=dx*ey-dy*ex;
    if abs(detJ)<1e-14, continue, end
    for col=ceil(x+min(0,min(dx,ex))):floor(x+max(0,max(dx,ex)))
        for row=ceil(y+min(0,min(dy,ey))):floor(y+max(0,max(dy,ey)))
            f=((col-x)*ey-(row-y)*ex)/detJ;
            g=((row-y)*dx-(col-x)*dy)/detJ;
            if min(f,min(g,1-f-g)) < -1e-9, continue, end
            d=z+dz*f+ez*g;
            if d>depth(row,col)
                depth(row,col)=d; face(row,col)=i; u(row,col)=f; w(row,col)=g;
            end
        end
    end
end
J=find(face); L=double(face(J));
if angles(2)<0
    I=find(p(:,3)==0);
    [~,j]=sort(atan2(p(I,2),p(I,1)));
    view.rim=v(I(j([1:end 1])),1:2);
end
view.size=[ny nx]; view.I=J; view.face=L; view.R=R;
view.W=[1-u(J)-w(J),u(J),w(J)];
if ss==1
    view.edge=face(J-1)==0 | face(J+1)==0 | face(J-ny)==0 | face(J+ny)==0;
else
    interior=face>0;
    for layer=1:ss+1
        interior=conv2(double(interior),[0 1 0;1 1 1;0 1 0],'same')==5;
    end
    view.edge=~interior(J);
end
end
