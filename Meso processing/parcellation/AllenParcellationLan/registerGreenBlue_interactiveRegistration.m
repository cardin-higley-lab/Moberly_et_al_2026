function [tform] = registerGreenBlue(moving,fixed,R,C,outputPath)
%register two color images acquired with two cameras 
minval=min(fixed,[],2);
maxval = max(fixed,[],2);
minval2=min(moving,[],2);
maxval2 = max(moving,[],2);

fixed_diffframe1 =imadjust( mat2gray(reshape(maxval-minval, R, C)));
moving_diffframe2 = imadjust(mat2gray(reshape(maxval2-minval2, R, C)));

[MOVINGREG] = registerImages(moving_diffframe2,fixed_diffframe1);
str='N';
while strcmp(str,'N')
    tform=MOVINGREG.Transformation;
    fixedRefObj=MOVINGREG.SpatialRefObj;
    movingRefObj=imref2d(size(moving_diffframe2)); 
    moving_reg = imwarp(reshape(maxval2,R,C), movingRefObj, tform, 'OutputView', fixedRefObj, 'Fillvalues',0);
    %plot existing registration images
    h3=figure;subplot(2,2,1),imshow(imadjust(mat2gray(reshape(maxval,R,C))));title('Before Fixed');
    subplot(2,2,2),imshow(imadjust(mat2gray(reshape(maxval2,R,C))));title('Before Moving');
    subplot(2,2,3),imshow(imadjust(mat2gray(reshape(maxval,R,C))));title('After Fixed');
    subplot(2,2,4),imshow(imadjust(mat2gray(moving_reg)));title('After Moving');
    outFile=fullfile(outputPath,'GreenBlueRegistration.fig');
    saveas(h3,outFile,'fig');
    
    % check the output of registration amd allow interactive use if not good
    prompt = 'Is the registration satisfactory, if not we will do it interactively? Y/N [Y]: ';
    str = input(prompt,'s');
    if isempty(str)|| strcmp(str,'Y')
        disp('Continuing on without additional modification to registration')
        break;
    end
    disp('This will open the matlab GUI for registration estimation. Start with multimodal intensity registration with followin settings: Normalize: Yes; Transformation: rigid')
    disp('Use default parameters but can be helpful to reduce radius to increase registration quality');
    disp('When done, click export to export to workspace');
    clear MOVINGREG;evalin( 'base', 'clear movingReg' )
    registrationEstimator(moving_diffframe2,fixed_diffframe1);
    prompt = 'Press any key when you are done: ';
    string2 = input(prompt,'s');
    MOVINGREG = evalin('base','movingReg');
end 
%create a flickering tif file to see before and after registration 
h1=imadjust(mat2gray(reshape(maxval,R,C))); 
outFile=fullfile(outputPath,'Before_reg.tif');
imwrite(im2uint16(h1),outFile ,'tif');
h1 = imadjust(mat2gray(reshape(maxval2,R,C))); 
imwrite(im2uint16(h1), outFile,'WriteMode', 'append');

h2=imadjust(mat2gray(reshape(maxval,R,C))); 
outFile=fullfile(outputPath,'After_reg.tif');
imwrite(im2uint16(h2),outFile ,'tif');
h2 =(imadjust(mat2gray(moving_reg)));
imwrite(im2uint16(h2), outFile,'WriteMode', 'append');

end




