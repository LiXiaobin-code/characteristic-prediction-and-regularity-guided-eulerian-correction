function write_pdf(fig,name)
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out = fullfile(root,'figures');
if ~isfolder(out), mkdir(out), end
print(fig,fullfile(out,[name '.pdf']),'-dpdf','-vector','-r300')
end
