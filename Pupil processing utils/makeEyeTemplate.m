% EYE/PUPIL ALIGNMENT CODE

% USE: 
% 1) to grab croped eye/pupil from a face video
% 2) use manual control point transform to warp to template image 
% 3) save transformed movie
% *************************************************************************
% 4) extract pupil data with facemap
%**************************************************************************

% input folder path to face video
% for example: videoPath = 'W:\Andrew\local scop experiment\scop06\04282026_amscop06_vis03';

function makeEyeTemplate(videoPath)

    f = dir([convertStringsToChars(videoPath) '\*.avi']);
    TF = contains({f.name}, 'face'); % assumes face video is named with FACE
    filename = fullfile(f(TF).folder,f(TF).name);
    template = VideoReader(filename);

    % grab frame
    % need flag for 2p to grab frame ~100 and invert

    twoPFlag = 0; % change to zero if meso, will invert if set to 1 

    if twoPFlag
     tmplateFrame = read(template,120);
     % invert
     tmplateFrame = 255-tmplateFrame;
    else
     tmplateFrame = read(template,2);
    end

    % crop:
    % draw box around the eye and get coords for cropping
    figure()
    imagesc(tmplateFrame); hold on
    h1= imrect(gca,[770,120,200,200]);
    wait(h1);
    roi_face=h1.createMask;
    cropcood=round(h1.getPosition);
    eyerect_crop=[cropcood(2),cropcood(2)+cropcood(4),cropcood(1),cropcood(1)+cropcood(3)];

    tmplateFrameCropped = tmplateFrame(cropcood(:,2):cropcood(:,2)+cropcood(:,4),cropcood(:,1):cropcood(:,1)+cropcood(:,3));
    templateEYE = tmplateFrameCropped;
    outfile = strcat(videoPath,'\templateEYE.mat');
    save(outfile,'templateEYE');
    
end