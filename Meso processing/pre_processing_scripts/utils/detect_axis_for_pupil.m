function detect_axis_for_pupil(outputpath, datapath, daysession, animal, ...
    overwrite)
% Semi-supervised for detection of pupil axis. Reads mp4 or avi file 
%  and creates an output file with a '_axisroi' suffix
% input - 
%   datapath                       - path to read input files
%   outputpath                     - path to save output files
%   daysession                     - a list of days for processing
%   animal                         - a list of animals as a char array
%   overwrite_avimp4_2axisroi      - if to overwrite output file if exists
%   Written by Lan Tang
%   editted by Hadas Ben Esti 6/28/19


animal=char(animal);
previousanimal = '';
day=-1;
for filenum=1:size(daysession,1)
    current_animal=animal(filenum,:);
    if (day~=daysession(filenum,1)) || ~strcmp(previousanimal,current_animal)
        outfile = fullfile(outputpath, current_animal, [current_animal,'_D',num2str(daysession(filenum,1)), '_axisroi.mat']);
        if exist(outfile,'file')&& ~overwrite
            day=daysession(filenum,1);
            previousanimal=current_animal;
            continue;
        end
        data_time_stamp_filename=fullfile(datapath,current_animal,strcat(current_animal,'_D',num2str(daysession(filenum,1))));
        display(strcat('draw long axis and roi:  ', data_time_stamp_filename));
        video=dir(strcat(data_time_stamp_filename,'_*.mp4'));
        if isempty(video)
            video=dir(strcat(data_time_stamp_filename,'_*.avi'));
        end
        mov=fullfile(video.folder,video.name);
        
        if exist(mov,'file')
            [roi_eye,roi_face,eyerect,facerect,thres,thres2,thres3]=longaxisdraw_meso(mov);
            save(fullfile(outputpath, current_animal, strcat(data_time_stamp_filename,'_axisroi.mat')),'roi_eye','roi_face','eyerect','facerect','thres','thres2','thres3');
            
        else
            display(strcat(data_time_stamp_filename,'pupil video not exist'));
        end
        
        day=daysession(filenum,1);
        previousanimal=current_animal;
    end
end