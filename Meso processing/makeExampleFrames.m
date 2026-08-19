function[h1]= makeExampleFrames(timepoint1,timepoint2,preEventWin,fsimaging,Data,R,C,parcells,eventName,figuresFolder,climit)
% function to make xample brain maps and videos
frame1=round((timepoint1+preEventWin)*fsimaging);
frame2=round((timepoint2+preEventWin)*fsimaging);
AveVideo=squeeze(nanmean(cell2mat(Data),2));
AveVideo1=AveVideo(frame1,:)'; cmap = [ 1 1 1 ; parula(200) ];
ReshapedVideo1=reshape(AveVideo1,R,C);
%image frame at timepoint1 
h1=figure;subplot(2,1,1);imagesc(ReshapedVideo1); colormap(cmap); caxis(climit);colorbar;axis off; box off; title(strcat(eventName,num2str(timepoint1),'s'))
%plot parcell boundaries for all parcells except superior/inferiorcolliculi and cingulate/prelimbic cortex
hold on; 
parcells=parcells(:,:,[1:22,27:52]); 
for k=1:size(parcells,3)
    E=parcells(:,:,k);
    [B,~] = bwboundaries(E);hold on;
    for k = 1:length(B)
        boundary = B{k};
        plot(boundary(:,2), boundary(:,1), 'k', 'LineWidth', 0.1)
    end
end
hold off;

%image frame at timepoint1
AveVideo2=AveVideo(frame2,:)';
ReshapedVideo2=reshape(AveVideo2,R,C);
subplot(2,1,2);imagesc(ReshapedVideo2); colormap(cmap); caxis(climit);colorbar;axis off; box off;  title(strcat(eventName,num2str(timepoint2),'s'))
hold on; 
for k=1:size(parcells,3)
    E=parcells(:,:,k);
    [B,~] = bwboundaries(E);hold on;
    for k = 1:length(B)
        boundary = B{k};
        plot(boundary(:,2), boundary(:,1), 'k', 'LineWidth', 0.1)
    end
end
hold off;

%make event movie 
videoName=fullfile(figuresFolder,eventName);
video=AveVideo';
finvideo=reshape(video,R,C,size(video,2));
%makeMovie(videoName,finvideo,climit,fsimaging);
end