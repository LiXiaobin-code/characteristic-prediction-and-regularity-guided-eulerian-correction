function save_circle(out,method,k,turns,U)
for j=1:numel(turns)
    turn=turns(j);
    samples=U(:,:,j);
    assert(all(isfinite(samples),'all'))
    save(fullfile(out,sprintf('%s_%d.mat',method,turn)),'k','turn','samples')
end
end
