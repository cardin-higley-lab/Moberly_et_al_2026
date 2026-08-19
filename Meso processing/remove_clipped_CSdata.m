function [data_clean, clean_trials_list] = remove_clipped_CSdata(data_in, multi_v)
    
    %Written by Mark Jackson 1/18/2010
    
    %Changed by N. Totah 5/30/2010 to remove trials with voltage over 3SD
    %from mean signal across the entire session
    
    %Thus function used by wavelet oscillation tools to clean raw data
    %file.
    %The input array "data_in" should be the out put of the funtion
    %"get_Nex_CS_data"
    %The output is a clean data array and a list of the good trials.  This
    %list is used as input to selctect the appropriate spike data obtained
    %from the function "get_Nex_Spike_data"
    
    data_all=[];
        for trial_num=1:size(data_in,2)
            data_trial=data_in(:,trial_num);
            data_all=[data_all;data_trial];
        end
        
        overall_mean=mean(data_all);
        overall_std=std(data_all);
        max_voltage=overall_mean+(multi_v*overall_std);
        min_voltage=-1*(overall_mean+(multi_v*overall_std));
        
        bad_trial_list=[];
        clean_trials_list=[];
        for trial_num=1:size(data_in,2)
            data_trial=data_in(:,trial_num);
            data_trial_clip=find(data_trial >= max_voltage | data_trial <= min_voltage);
            test=isempty(data_trial_clip);
            if test==1
            clean_trials_list=[clean_trials_list;trial_num];
           
            else bad_trial_list=[bad_trial_list;trial_num];
            end
        end
        data_clean=data_in(:,clean_trials_list);
    
   
    
%     max_clipped_time_allowed = 0.2;  %set the maximum duration of clipped data allowed, higher amounts will cause that trial to be excluded
%     Max_amplitude_allowed = 9.99; %The maximum absolute value of A/D aquisition is 10.0, but should set this value to slightly less to account for sampling interval, 9.99 is a good value
%     dt = .001; 
%     [dur, trial_n]=size(data_in);
%     clean_trial_index=1;
%     for trials_index = 1:trial_n
%         a_trial=abs(data_in(:,trials_index));
%         ind=find(a_trial >=Max_amplitude_allowed);
%         if length(ind)*.001 <= max_clipped_time_allowed
%             clean_trials_list(clean_trial_index)=trials_index;
%             clean_trial_index=clean_trial_index +1;
%         end
%     end
%         
% 
%         data_clean =data_in(:,clean_trials_list) ;


        
        
end