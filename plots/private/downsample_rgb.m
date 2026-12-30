function small=downsample_rgb(im,outSize,ss)
% Lanczos filter with three lobes, separable in the two image directions.
small=zeros([outSize 3],'uint8');
Y=weights(outSize(1),ss);
X=weights(outSize(2),ss);
for j=1:3
    small(:,:,j)=uint8(Y*double(im(:,:,j))*X');
end
end

function W=weights(n,s)
centre=(1:n)'*s-(s-1)/2;
idx=floor(centre)+(-3*s+1:3*s);
z=pi*(idx-centre)/s;
w=ones(size(z));
ii=z~=0;
w(ii)=sin(z(ii))./z(ii).*sin(z(ii)/3)./(z(ii)/3);
rows=repmat((1:n)',1,size(idx,2));
ok=idx>=1 & idx<=n*s;
W=sparse(rows(ok),idx(ok),w(ok),n,n*s);
W=spdiags(1./sum(W,2),0,n,n)*W;
end
