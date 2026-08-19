function normalize_pupil_by_dark_light_changes(outputpath, daysession, animal, ...
    overwrite)
rf=0;

for filenum=1:size(daysession,1)
    current_animal=animal(filenum,:);
    data_time_stamp_filename=fullfile(outputpath,current_animal,strcat(current_animal,'_D',num2str(daysession(filenum,1))));
    if exist(strcat(data_time_stamp_filename,'_whisker_clean.mat'), 'file') && ...
            ~overwrite
        continue;
    end
    display(strcat('pupilsize nad whisker normalization: ',data_time_stamp_filename));
    
    load(strcat(data_time_stamp_filename,'_pupil.mat'));
    load(strcat(data_time_stamp_filename,'_axisroi.mat'));
    load(strcat(data_time_stamp_filename,'.mat')); % load in the diode information
    load(strcat(data_time_stamp_filename,'_binary.mat'));
    if rf==0
        [starton,~]=squaredetect(startsig,0.05);
        diodetiming=data(starton(1)-50*5000:starton(1)-5*5000,3);
        diodetiming=tsmovavg(diodetiming,'s',50,1); %diode
        diodetiming=diodetiming-nanmean(diodetiming(1:1000));
        diodetiming=(diodetiming/max(diodetiming)>0.5)-(diodetiming/min(diodetiming)>0.5);
        
        % clean up diode timing
        [on,off]=squaredetect(diodetiming,0.05);
        [on2,off2]=squaredetect(-diodetiming,0.05);
        k=1;
        delete=[];
        for k=1:min(length(on),length(off))
            if off(k)-on(k)<1500 %flickering or long-lasting background
                delete=[delete;k];
            end
        end
        on(delete)=[];
        off(delete)=[];
        
        diodetiming=zeros(size(diodetiming));
        for k=1:min(length(on),length(off))
            diodetiming(on(k):off(k))=1;
            if k==min(length(on),length(off))
                diodetiming(off(k):off2(end))=-1;
            else
                diodetiming(off(k):on(k+1))=-1;
            end
        end
        
        load(strcat(data_time_stamp_filename,'_binary.mat'));
        [pupon,pupoff]=squaredetect(pupilframe,0.05);
        pupon=pupon(1:length(pupoff));
        
        areaii_sort=sort(areaii(~isnan(areaii)));
        if length(areaii_sort)<200
            y_min_all=NaN;
            y_max_all=NaN;
        else
            y_min_all=nanmedian(areaii_sort(100:150));
            areaii_sort=sort(areaii(~isnan(areaii)),'descend');
            y_max_all=nanmedian(areaii_sort(100:150));
        end
        
        % or automatically detect peaks and valleys
        diodetiming(1:100)=0;
        [whiteon,whiteoff]=squaredetect(-diodetiming>0.1,0.05); % detects diode valleys ---white screen
        [blackon,blackoff]=squaredetect(diodetiming>0.1,0.05); % detects diode peaks ---black screen
        y_automin=nan(length(blackon),1);
        y_automax=nan(length(blackon),1);
        for i=1:length(blackon)
            st=find(pupon>whiteon(i),1);
            ed=find(pupon>whiteoff(i),1);
            areaii_sort=sort(areaii(st:ed));
            areaii_sort=areaii_sort(~isnan(areaii_sort));
            try
                y_automin(i)=nanmedian(areaii_sort(1:round(0.01*(ed-st)))); % median of the min 1%
            catch
                display('No automin detected in this cycle');
            end
            areaii_sort=sort(areaii(st:ed),'descend');
            areaii_sort=areaii_sort(~isnan(areaii_sort));
            st=find(pupon>blackon(i),1);
            ed=find(pupon>blackoff(i),1);
            try
                y_automax(i)=nanmedian(areaii_sort(1:round(0.01*(ed-st)))); % median of the max 1%
            catch
                display('No automax detected in this cycle');
            end
        end
        autominpupil=min([y_automin;y_min_all]);
        automaxpupil=max([y_automax;y_max_all]);
        
        areaii_autominpup=areaii./autominpupil;
        areaii_automaxpup=areaii./automaxpupil;
        areaii_autonorm=(areaii-autominpupil)./(automaxpupil-autominpupil);
        % or normalize by maxeyesize
        load(strcat(data_time_stamp_filename,'_axisroi.mat'))
        eyesize=sum(sum(roi_eye));
        areaii_maxeye=areaii./eyesize;
        
        save(strcat(data_time_stamp_filename,'_pupil.mat'),'areaii','centerx','centery','circularity');
        save(strcat(data_time_stamp_filename,'_pupilnorm.mat'),'areaii','centerx','centery','circularity',... %'y_max','y_min','areaii_minpup','areaii_maxpup',
            'y_automax','y_automin','areaii_autominpup','areaii_automaxpup','areaii_autonorm','eyesize','areaii_maxeye');
    end
    
    load(strcat(data_time_stamp_filename,'_roi.mat'))
    t=quantile(roiint,0.95);
    ind=roiint>t | centerx<quantile(centerx,0.01)| centerx>quantile(centerx,0.99)|centery<quantile(centery,0.01)| centery>quantile(centery,0.99);
    areaii(ind)=NaN;
    centerx(ind)=NaN;
    centery(ind)=NaN;
    circularity(ind)=NaN;
    
    areaii_new=medfilt1(areaii,3);
    areaii_new=fillmissing(areaii_new,'nearest');
    areaii_new(areaii_new<quantile(areaii_new,0.01))=NaN;
    areaii_new=fillmissing(areaii_new,'nearest');
    
    trace=areaii_new(2000:end);
    bl = nanmedian(trace(trace <= quantile(trace, 0.01)));
    blmax=nanmedian(trace(trace >= quantile(trace, 0.99)));
    areaii_blnorm=(areaii_new-bl)./(blmax-bl);
    areaii_bldivide=areaii_new./bl;
    areaii_eyenorm=areaii_new./eyesize;
    
    areaii=areaii_new;
    save(strcat(data_time_stamp_filename,'_pupil_clean.mat'),'areaii','centerx','centery','circularity');
    save(strcat(data_time_stamp_filename,'_normpupil.mat'),'areaii','bl','blmax','areaii_eyenorm','areaii_blnorm','areaii_bldivide');
    
    % binarize whisking movement
    load(strcat(data_time_stamp_filename,'_whisker.mat'))
    
    temp=lowpass(whisker,2,30);
    temp=smooth(temp,60);
    temp=1-(temp-quantile(temp,0.05))./(quantile(temp,0.95)-quantile(temp,0.05));
    whiskthres=0.5;
    whisk_binary=temp>whiskthres;
    whisk_binary(1:2)=0;
    
    [whiskon,whiskoff]=squaredetect(whisk_binary,0.05);
    for k=1:length(whiskoff)
        if whiskoff(k)-whiskon(k)<60 % eliminate short whisking
            whisk_binary(whiskon(k):whiskoff(k))=0;
        end
    end
    
    [whiskon,whiskoff]=squaredetect(whisk_binary,0.05);
    whiskondelete=[];
    for k=1:min(length(whiskon),length(whiskoff))-1
        if whiskon(k+1)-whiskoff(k)<60 %short break
            whiskondelete=[whiskondelete;k+1];
        end
    end
    whiskon(whiskondelete)=[];
    whiskoff(whiskondelete-1)=[];
    
    whisk_binary=zeros(size(whisk_binary));
    for k=1:min(length(whiskon),length(whiskoff))
        whisk_binary(whiskon(k):whiskoff(k))=1;
    end
    whisk_binary(1:2)=0;
    save(strcat(data_time_stamp_filename,'_whisker_clean.mat'),'whisk_binary','whiskthres');
    
    %close all;
    clearvars -except daysession animal filenum pathname rf;
    
    
end

