function extract_roi_intensity_detect_pupil_size_and_whiskering(animal, ...
    daysession, datapath, outputpath, overwrite)
% Extract roi intensity detect pupil size_and whiskering. 
% Reads mp4/avi file and _axisroi.mat file creates output files eding 
%  with _roi, _pupil, _whisker
%
% input - 
%   datapath                       - path to read input files
%   outputpath                     - path to save output files
%   daysession                     - a list of days for processing
%   animal                         - a list of animals as a char array
%   overwrite_avimp4__axisroi_2_roi_pupil_whisker - if to overwrite output
% 
%   Written by Lan Tang
%   editted by Hadas Ben Esti 6/28/19

pointdist=@(a,b) sqrt(sum((a-b).^2));
warning off;
for filenum=1:size(daysession,1)
    current_animal=animal(filenum,:);
    
    data_time_stamp_filename=fullfile(datapath,current_animal,strcat(current_animal,'_D',num2str(daysession(filenum,1))));
    output_time_stamp_filename=fullfile(outputpath,current_animal,strcat(current_animal,'_D',num2str(daysession(filenum,1))));
    if exist(strcat(output_time_stamp_filename,'_roi.mat'), 'file') &&...
        exist(strcat(output_time_stamp_filename,'_pupil.mat'), 'file') &&...
        exist(strcat(output_time_stamp_filename,'_whisker.mat'), 'file') && ...
        ~overwrite
    continue;
    end
    display(strcat('pupil and blink detecting: ',data_time_stamp_filename));
    video=dir(strcat(data_time_stamp_filename,'_*.mp4'));
    if isempty(video)
        video=dir(strcat(data_time_stamp_filename,'_*.avi'));
    end
    mov=fullfile(video.folder,video.name);
    
    if exist(strcat(data_time_stamp_filename,'_axisroi.mat'),'file')
        load(strcat(data_time_stamp_filename,'_axisroi.mat'))
        
        if exist(strcat(data_time_stamp_filename,'.mp4'),'file')
            mov=strcat(data_time_stamp_filename,'.mp4');
        elseif exist(strcat(data_time_stamp_filename,'.avi'),'file')
            mov=strcat(data_time_stamp_filename,'.avi');
        end
        %[roiint,areaii,centerx,centery,framenum]=lt_circlesdetect(mov,longaxis,roi,0.995);
        [roiint,areaii,centerx,centery,circularity,whisker,framenum]=pupwhiskdetect_mesoimaging(mov,eyerect,facerect,roi_eye,roi_face,thres,thres2,thres3);
        
        %roiint=sgolayfilt(roiint,1,91);
        save(strcat(output_time_stamp_filename,'_roi.mat'),'roiint');
        save(strcat(output_time_stamp_filename,'_pupil.mat'),'areaii','centerx','centery','circularity');
        save(strcat(output_time_stamp_filename,'_whisker.mat'),'whisker');
        clearvars -except filenum daysession animal pathname;
    else
        display(strcat(data_time_stamp_filename,'_axisroi.mat not exist'));
    end
end
