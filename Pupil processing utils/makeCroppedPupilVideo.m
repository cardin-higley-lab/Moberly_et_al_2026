% outputs new aligned pupil video based on template eye input

function makeCroppedPupilVideo(videoPath,templatePath)

    % path to template
    load(templatePath) %should load in variable named templateEYE.mat
    % path to raw video

    rawVid = VideoReader(videoPath);
    frm = double(rgb2gray(read(rawVid,1000)));

    invert = 0; % flag for inverting or not

    if invert == 1
        frm = frm*-1;
    end

    figure()
    set(gcf,'position',[300 300 500 800])
    subplot(2,1,1)

    imagesc(frm); hold on
    h1= imrect(gca,[770,120,200,200]);
    wait(h1);
    roi_face=h1.createMask;
    cropcood=round(h1.getPosition);
    eyerect_crop=[cropcood(2),cropcood(2)+cropcood(4),cropcood(1),cropcood(1)+cropcood(3)];
    imCrop = frm(cropcood(:,2):cropcood(:,2)+cropcood(:,4),cropcood(:,1):cropcood(:,1)+cropcood(:,3));

    subplot(2,1,2)
    imagesc(imCrop);

    % map to template
    [R,C] = size(imCrop);

    insig = reshape(imCrop,R*C,[]);


    % mat2gray?
    insig = mat2gray(insig);

    % rescale if its hard to see image vs template

    resclLOW = 0;
    resclHI = 0.30;
    insig = imadjust(insig,[resclLOW resclHI]);

    template = templateEYE;
    [pixX,pixY] = size(template);
    %cnterX = round(pixX/2);
    %cnterY = round(pixY/2);
    % CHANGED FROM OG 07-22 AHM
    cnterX = round(pixX/2);
    cnterY = round(pixY/2);

    val = 10; % DEFAULT IS 20;

    %movingPoints = [[cnterX+val cnterY]; [cnterX-val cnterY];[cnterX cnterY+val];[cnterX cnterY-val]]; 

    val = 30; % DEFAULT IS 20;

    [pixX,pixY] = size(imCrop);
    cnterX = round(pixX/2);
    cnterY = round(pixY/2);
    fixedPoints = [[cnterX+val cnterY]; [cnterX-val cnterY];[cnterX cnterY+val];[cnterX cnterY-val]]; 

    movingPoints = fixedPoints

    [tform,R,C] = controlPointsTransformEye(insig,template,R,C,movingPoints,fixedPoints);

    tmpFrame = read(rawVid,1000);
    tmpFrameCrop = tmpFrame(cropcood(:,2):cropcood(:,2)+cropcood(:,4),cropcood(:,1):cropcood(:,1)+cropcood(:,3));
    imTrans = transform_framesAM(reshape(tmpFrameCrop,R*C,[]), tform, R, C);

    % CHECK PRE AND POST OVERLAP

    figure()
    tmp = reshape(imTrans,R,C);
    subplot(1,3,1);
    imagesc(template)

    subplot(1,3,2);
    imagesc(tmp)

    c = imfuse(template,tmp);
    subplot(1,3,3);
    imagesc(c)
    %
    % save cropped and aligned video
    [filepath,name,ext] = fileparts(videoPath);
    newVidName = strcat(filepath,'\croppedAlignedPupil.avi');
    outVid = VideoWriter(newVidName);
    open(outVid)

    % loop through and crop and transform each frame of original movie
    for i = 1:rawVid.NumFrames

        % grab image frame
        frm = double(rgb2gray(read(rawVid,i)));
        % crop it
        imCrop = frm(cropcood(:,2):cropcood(:,2)+cropcood(:,4),cropcood(:,1):cropcood(:,1)+cropcood(:,3));
        % transform it
        imTrans = transform_framesAM(reshape(imCrop,R*C,[]), tform, R, C);
        % reshape
        imTrans = reshape(imTrans,R,C,[]);
        % convert range to 0-1

        % if 2P invert!
        if invert
            imTrans=255-imTrans;
        end

        imTrans = imTrans./255;
        % top hat transform?
        %imTrans=imbothat(imTrans,strel('disk',50));
        % save it to the video
        writeVideo(outVid,imTrans);
        if mod(i,100)==0
            display(strcat('pupil video crop ', videoPath,'  ',num2str(i), ' out of ', num2str(rawVid.NumFrames)));
        end
    end

    close(outVid);
end
