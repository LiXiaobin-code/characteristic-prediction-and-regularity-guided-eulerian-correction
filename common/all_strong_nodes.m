function strong=all_strong_nodes(m,owner)
strong=true(m.N,1);
strong(m.t(owner~=1,:))=false;
end
