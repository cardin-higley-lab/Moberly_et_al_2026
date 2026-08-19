DataFolder = 'Z:\GRABS_Data\AnalyzedData\grabAM06\imaging with 575 excitation\11242019_grabAM06_airpuffs\';
pupilCamSR=10; 
% load the proc file 


% load the spike2 file 



%pupil area 
pupil=proc.pupil.area; 
wholeFaceSVD=proc.motSVD{1,1}(:,1);
whiskerSVD=proc.motSVD{1,2}(:,1); 
figure; h1=subplot(3,1,1), plot(pupil); h2=subplot(3,1,2), plot(wholeFaceSVD); h3=subplot(3,1,3),plot(whiskerSVD); linkaxes([h1,h2,h3],'x'); 

%pupil camera checks 
diffCam=diff(timing.pupilcamstart); 


%line up triggers and video frames
pupilTimeStamps=timing.pupilcamstart(1:length(pupil)); 
