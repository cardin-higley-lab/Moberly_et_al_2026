function [h1]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,color,tstamps)
h1=figure;
if strcmp(color,'single')
    mean_V1S1=squeeze((meananimals(V1Idx,S1bIdx,:))); sem_V1S1=squeeze((semanimals(V1Idx,S1bIdx,:))); uppersem_V1S1=ifisherz(mean_V1S1+sem_V1S1); lowersem_V1S1=ifisherz(mean_V1S1-sem_V1S1);
    mean_S1M2=squeeze((meananimals(M2Idx,S1bIdx,:))); sem_S1M2=squeeze((semanimals(M2Idx,S1bIdx,:))); uppersem_S1M2=ifisherz(mean_S1M2+sem_S1M2); lowersem_S1M2=ifisherz(mean_S1M2-sem_S1M2);
    mean_V1M2=squeeze((meananimals(V1Idx,M2Idx,:))); sem_V1M2=squeeze((semanimals(V1Idx,M2Idx,:))); uppersem_V1M2=ifisherz(mean_V1M2+sem_V1M2); lowersem_V1M2=ifisherz(mean_V1M2-sem_V1M2);
    plot(tstamps,ifisherz(mean_V1S1),'k');box off; hold on;
    xfill=([tstamps;flipud(tstamps)]);
    yfill=([lowersem_V1S1;flipud(uppersem_V1S1)]);
    xa1=fill(xfill,yfill,'g','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_S1M2),'k');box off; hold on;
    yfill=([lowersem_S1M2;flipud(uppersem_S1M2)]);
    xa2=fill(xfill,yfill,'b','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_V1M2),'k');box off; hold on;
    yfill=([lowersem_V1M2;flipud(uppersem_V1M2)]);
    xa3=fill(xfill,yfill,'r','EdgeColor','None','facealpha',.5); hold on;
    legend([xa1,xa2,xa3],[{'V1S1'},{'S1M2'},{'V1M2'}]);
    ylabel(' r');xlabel('Time (s)');box off;
elseif strcmp(color,'dual')
    mean_V1=squeeze((meananimals(V1Idx,V1Idx,:))); sem_V1=squeeze((semanimals(V1Idx,V1Idx,:))); uppersem_V1=ifisherz(mean_V1+sem_V1); lowersem_V1=ifisherz(mean_V1-sem_V1);
    mean_S1=squeeze((meananimals(S1bIdx,S1bIdx,:))); sem_S1=squeeze((semanimals(S1bIdx,S1bIdx,:))); uppersem_S1=ifisherz(mean_S1+sem_S1); lowersem_S1=ifisherz(mean_S1-sem_S1);
    mean_M2=squeeze((meananimals(M2Idx,M2Idx,:))); sem_M2=squeeze((semanimals(M2Idx,M2Idx,:))); uppersem_M2=ifisherz(mean_M2+sem_M2); lowersem_M2=ifisherz(mean_M2-sem_M2);
    plot(tstamps,ifisherz(mean_V1),'k');box off; hold on;
    xfill=([tstamps;flipud(tstamps)]);
    yfill=([lowersem_V1;flipud(uppersem_V1)]);
    xa1=fill(xfill,yfill,'g','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_S1),'k');box off; hold on;
    yfill=([lowersem_S1;flipud(uppersem_S1)]);
    xa2=fill(xfill,yfill,'b','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_M2),'k');box off; hold on;
    yfill=([lowersem_M2;flipud(uppersem_M2)]);
    xa3=fill(xfill,yfill,'r','EdgeColor','None','facealpha',.5); hold on;
    legend([xa1,xa2,xa3],[{'V1'},{'S1'},{'M2'}]);
    ylabel(' r');xlabel('Time (s)');box off;
end
end
