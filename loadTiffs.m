% given a folder path containing raw tiffs (gcamp frames)
% will save mat file of full movie

function blue_raw = loadTiffs(folderPath)

	% check to make sure blue_raw does not already exist
    fname = strcat(folderPath,'\blue_raw.mat');
    if isfile(fname) == 1
        disp('blue_raw.mat file already exists'); 
    end

    tiffsPath = folderPath;
    % get name of first image
    f = dir([convertStringsToChars(tiffsPath) '\*.tif']);
    % how many images:
    images_names = {f(:).name};
    disp(strcat('loading_',num2str(numel(images_names)),'_images'))

    % grab first image to get size:
    fname = f(1,1).name;
    folder = f(1,1).folder;

    testim = imread(strcat(folder,'\',fname));
    % grab dimensions:
    [R,C] = size(testim);

    blue_raw = zeros(R,C,numel(images_names));

    % load in tiffs
    for kk = 1:size(blue_raw,3)
        fname = f(kk).name;
        folder = f(kk).folder;
        im = double(imread(strcat(folder,'\',fname))); %load in image

        disp(strcat('loading_tif',num2str(kk)))

        blue_raw(:,:,kk) = im;
    end


    % save blue_raw
    rawGreenMovieFilename = strcat(f(1,1).folder,'\blue_raw.mat');
    disp('saving raw blue movie')
    save(rawGreenMovieFilename,'blue_raw','-v7.3');

    clear rawMovie
end