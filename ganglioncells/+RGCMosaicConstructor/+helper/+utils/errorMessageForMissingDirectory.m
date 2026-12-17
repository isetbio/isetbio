function errorMessageForMissingDirectory(missingDirectory)
    errorMessage = sprintf('\nDirectory ''%s'' does not exist.\n', missingDirectory);
    url = 'https://github.com/isetbio/isetbio/wiki/Retinal-ganglion-cell-(RGC)-mosaics';
    hypertext = "Please visit the ISETBio Wiki for instructions (section: ''Configuring ISETBio to access RGC resources and run RGC simulations''.";
    fprintf(2,'%s <a href="matlab: web(''%s'') ">%s</a>\n',errorMessage,url,hypertext);
    error('Quiting ...');
end

