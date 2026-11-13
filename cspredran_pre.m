clear;close
load('pred_pre.mat')
load('time_pre.mat')

fr=5;
Az=Azraw(:,1:fr:end);
t=t1(1:fr:end);

tic
%% NExT
maxlags=size(Az,2)-1;
refch=[1];
t2=t; t=t2(1:maxlags+1);
Az3= NExTT(Az,refch,maxlags);

%% omp
L=30; % the number of atoms of interest
Az1=Az3;
a=0:0.0002:0.2;  % damping range
b=0:0.002:5;  % frequency range
% dict
for ii=1:length(b)
    for kj=1:length(t)
        D3(ii,kj)=sin(2*pi*b(ii)*t(kj)); 
        D4(ii,kj)=cos(2*pi*b(ii)*t(kj));
    end
end
D3=normrows(D3);
D4=normrows(D4);
residual=Az1;                        %initial the residual vector
D=[];
indx=[];                %initial the index vector
indx1=[];
aa1=[];
%the jth iter
for j=1:1:L
    proj=[];
    cof1=[];
    D5=[];
    D6=[];
    % search freq
    for ii=1:size(D3,1)
        if ismember(ii,indx)==1
            cof1(ii)=0;
        else
            cof1(ii)=norm([residual*D3(ii,:)';residual*D4(ii,:)']);
        end
    end
    %plot(cof1)
    [maxV,pos]=max(cof1);
    %store the index
    indx(j)=pos;
    % damping dict
    for ii=1:length(a)
        for kk=1:length(t)
            D5(ii,kk)=exp(-b(pos)*2*pi*a(ii)*t(kk)/sqrt(1-a(ii)^2))*sin(b(pos)*2*pi*t(kk));
            D6(ii,kk)=exp(-b(pos)*2*pi*a(ii)*t(kk)/sqrt(1-a(ii)^2))*cos(b(pos)*2*pi*t(kk));
        end
    end
    D5=normrows(D5);
    D6=normrows(D6);
%     search damping
    for kk=1:size(D5,1)
        proj(kk)=norm([residual*D5(kk,:)';residual*D6(kk,:)']);
    end
    [maxV1,pos1]=max(proj);
    indx1(j)=pos1;
    D=[D;D5(pos1,:);D6(pos1,:)];
    %solve the Least squares problem.
    aa1=residual*pinv(D);
    %compute the residual in the new dictionary
    residual=residual-aa1*D;
end
fd1=indx'*0.002-0.002;
zeta1=indx1'*0.0002-0.0002;
sort=[1,2,3];
fd1=fd1(sort);
zeta1=zeta1(sort);
DD=[];
for ii=1:length(fd1)
    DD=[DD;D(sort(ii)*2-1:sort(ii)*2,:)];
end
D=DD; DD=[];
% dict of the original signal
for ii=1:length(fd1)
    for kj=1:length(t)
        D1(ii,kj)=exp(-zeta1(ii)*2*pi*fd1(ii)*t(kj)/sqrt(1-zeta1(ii)^2))*sin(2*pi*fd1(ii)*t(kj)); 
        D2(ii,kj)=exp(-zeta1(ii)*2*pi*fd1(ii)*t(kj)/sqrt(1-zeta1(ii)^2))*cos(2*pi*fd1(ii)*t(kj));
    end
end
for ii=1:length(fd1)
    for kj=1:length(t1)
        D7(ii,kj)=exp(-zeta1(ii)*2*pi*fd1(ii)*t1(kj)/sqrt(1-zeta1(ii)^2))*sin(2*pi*fd1(ii)*t1(kj));
        D8(ii,kj)=exp(-zeta1(ii)*2*pi*fd1(ii)*t1(kj)/sqrt(1-zeta1(ii)^2))*cos(2*pi*fd1(ii)*t1(kj));
    end
end

% cs pred
Aznumber=1:size(D7,2);
Aznumber1=1:fr:size(D7,2);
Aznumber2=Aznumber(~ismember(Aznumber,Aznumber1));
aa2=Az*pinv([D7(:,Aznumber1);D8(:,Aznumber1)]); 
Azpred1=aa2*[D7(:,Aznumber2);D8(:,Aznumber2)];
Az4(:,Aznumber1)=Az;
Az4(:,Aznumber2)=Azpred1;
Az4=Az4';

toc