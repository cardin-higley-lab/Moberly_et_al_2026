function[h]=colorImage(I,pixelWidthX)
Iflipped=flipud(I);
row=size(I,1); col=size(I,2); 
Iflipped(row+1,:)=0; Iflipped(:,col+1)=0; 

[X,Y]=meshgrid(1:size(Iflipped,1)); 

pixelWidthY=flipud(pixelWidthX(:)); 
newX=X; 
newY=Y; 
for i=2:size(X,2)
     prevX=newX(1,i-1); 
     nextX=prevX+pixelWidthX(i-1); 
    newX(:,i)= nextX;
    prevY=newY(i-1,1); 
     nextY=prevY+pixelWidthY(i-1); 
    newY(i,:)= nextY;
end 
h=figure;s=pcolor(newX,newY,Iflipped); s.LineStyle='none'; 
axisXMid=newX(1,:)+[pixelWidthX./2 0];
axisYMid=newY(:,1)+[pixelWidthY./2; 0];
xticks(axisXMid);yticks(axisYMid); 
y=ylim; y=flipud(y(:)); 
line(xlim,y,'Color',[0 0 0]); 
end 