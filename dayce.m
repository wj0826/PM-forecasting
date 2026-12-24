clc;
clear all
close all
nntwarn off;
format compact
tic
xx1=xlsread('day.xls','nanj','L402:M1479');
x2=xx1(:,2);
x3=hampel(x2);
disp(['CEEMD去噪中....................................................................'])
Nstd=0.2;
NR=500;
MaxIter=50;
[modes its]=ceemdan(x3,Nstd,NR,MaxIter);
[m,n]=size(modes);
xx1=modes(m,:);
xx2=modes(m-1,:);
xx3=modes(m-2,:);
xx5=modes(m-3,:);
xx4=sum(modes(2:m-4,:));
xxx=[xx1;xx2;xx3;xx5;xx4];
innum=5;
midnum=6;
outnum=1;
M=midnum*innum+outnum*midnum+midnum+outnum+midnum*midnum;
for t=1:5
    x1=xxx(t,:);
for k=1:9
   X(k,:)=x1(k:1069+k);
end
meas=X(1:6,:);
species=X(7,:);
[rrelief_idx,weights]=relieff(meas',species',10,'method','regression');
keep_idx=sort(rrelief_idx(1:5));
XX=meas(keep_idx,:);
input=XX;
output=X(7,:);
for kk=1:7
disp(['第',num2str(t),'个IMF,第',num2str(kk),'个验证周期....................................................................'])
input_train=input(:,1+(kk-1)*10:1000+(kk-1)*10);
output_train=output(:,1+(kk-1)*10:1000+(kk-1)*10);
[inputn_train,inputps_train]=mapminmax(input_train);
[outputn_train,outputps_train]=mapminmax(output_train);
[globalpres,globalpos]=awdosca_youhua(innum,midnum,outnum,inputn_train,outputn_train,M);
Xxx=globalpos';
w1=reshape(Xxx(1:midnum*innum),midnum,innum);
    w2=reshape(Xxx(midnum*innum+1:midnum*innum+outnum*midnum),outnum,midnum);
    w3=reshape(Xxx(midnum*innum+outnum*midnum+midnum+outnum+1:end),midnum,midnum);
    b1=reshape(Xxx(midnum*innum+outnum*midnum+1:midnum*innum+outnum*midnum+midnum),midnum,1);
    b2=reshape(Xxx(midnum*innum+outnum*midnum+midnum+1:midnum*innum+outnum*midnum+midnum+outnum),outnum,1);
    net.iw{1,1}=w1;
    net.lw{2,1}=w2;
    net.lw{1,1}=w3;
    net.b{1}=b1;
    net.b{2}=b2;
    net=newelm([-1 1;-1 1;-1 1;-1 1;-1 1],[6,1],{'tansig','purelin'});
    net.trainparam.epochs=1500;
    net.trainparam.lr=0.1;
    net.trainparam.goal=0.000001;
    net.trainparam.show=20;
    net=train(net,inputn_train,outputn_train);
    input_test_1step=input(:,1001+(kk-1)*10:1010+(kk-1)*10);
    pn_test_1step=mapminmax('apply',input_test_1step,inputps_train);
    y_1step=sim(net,pn_test_1step);
    predict_1step=mapminmax('reverse',y_1step,outputps_train)';
    pred_1step(t,1+(kk-1)*10:10+(kk-1)*10)=predict_1step';
    input_test_2step=[input_test_1step(2:end,:);predict_1step'];
    pn_test_2step=mapminmax('apply',input_test_2step,inputps_train);
    y_2step=sim(net,pn_test_2step);
    predict_2step=mapminmax('reverse',y_2step,outputps_train)';
    pred_2step(t,1+(kk-1)*10:10+(kk-1)*10)=predict_2step';
    input_test_3step=[input_test_1step(3:end,:);predict_1step';predict_2step'];
    pn_test_3step=mapminmax('apply',input_test_3step,inputps_train);
    y_3step=sim(net,pn_test_3step);
    predict_3step=mapminmax('reverse',y_3step,outputps_train)';
    pred_3step(t,1+(kk-1)*10:10+(kk-1)*10)=predict_3step';
end
X=[];
end

pred_1step=sum(pred_1step);
pred_2step=sum(pred_2step);
pred_3step=sum(pred_3step);

real_1step=x3(1007:1076)';
real_2step=x3(1008:1077)';
real_3step=x3(1009:1078)';

error_1step=pred_1step-real_1step;
error_2step=pred_2step-real_2step;
error_3step=pred_3step-real_3step;

RMSE_1step=sqrt(mse(error_1step));
MAE_1step=mae(error_1step);
MAPE_1step=mean(abs(error_1step./real_1step))*100;

RMSE_2step=sqrt(mse(error_2step));
MAE_2step=mae(error_2step);
MAPE_2step=mean(abs(error_2step./real_2step))*100;

RMSE_3step=sqrt(mse(error_3step));
MAE_3step=mae(error_3step);
MAPE_3step=mean(abs(error_3step./real_3step))*100;

ff1=-error_1step./real_1step;
ff2=-error_2step./real_2step;
ff3=-error_3step./real_3step;
for fe=1:70
    if ff1(fe)<-1
        ff1(fe)=-1;
    elseif ff1(fe)>1
        ff1(fe)=1;
    end
    An_1step(fe)=1-abs(ff1(fe));

    if ff2(fe)<-1
        ff2(fe)=-1;
    elseif ff2(fe)>1
        ff2(fe)=1;
    end
    An_2step(fe)=1-abs(ff2(fe));

    if ff3(fe)<-1
        ff3(fe)=-1;
    elseif ff3(fe)>1
        ff3(fe)=1;
    end
    An_3step(fe)=1-abs(ff3(fe));
end
FE_1step=mean(An_1step)*(1-std(An_1step));
FE_2step=mean(An_2step)*(1-std(An_2step));
FE_3step=mean(An_3step)*(1-std(An_3step));

biao1=[MAE_1step;RMSE_1step;MAPE_1step;FE_1step;MAE_2step;RMSE_2step;MAPE_2step;FE_2step;MAE_3step;RMSE_3step;MAPE_3step;FE_3step]
biao2=[real_1step;pred_1step;real_2step;pred_2step;real_3step;pred_3step];
biao3=[error_1step;error_2step;error_3step];














