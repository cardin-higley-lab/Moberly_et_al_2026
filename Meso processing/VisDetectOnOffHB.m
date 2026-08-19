function[StimOnTS, StimOffTS]= VisDetectOnOffHB(data,threshold1,threshold2,stimDur,spike2SR)
    visTrace = medfilt1(data,100); %
    vis=movavg(visTrace,'simple',50,'fill'); %last input describes how moving average is calculated at intial points; 'fill' - initial points are filled with NaNs
    vis=vis-nanmean(vis);
    vis=vis-nanmean(vis);
    vis=(vis/max(vis)>threshold1); %use 0.6 threshold to get ride of start and end artifacts
    [vison,visoff]=squaredetect(vis,threshold2);
    StimOnTS=vison*1/spike2SR;
    StimOffTS=visoff*1/spike2SR;
    tmp2=StimOffTS-StimOnTS; % remove artifact in stim on and stim off times if they are greater than stim duration + .2 s
    tmp3=find(tmp2>(stimDur+0.1) | (tmp2 <stimDur-0.1));
    if ~isempty(tmp3)
        StimOnTS(tmp3)=[];
        StimOffTS(tmp3)=[];
    end
end