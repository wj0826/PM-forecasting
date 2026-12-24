clc;
clear all
close all
nntwarn off;
format compact
tic
runs=50;
xx1=xlsread('hour.xls','nanjwinter','L2:M1677');% 统一数据：南京冬季（nanjwinter）
POLLUTANT=2;% 1=PM10, 2=PM2.5
x2=xx1(:,POLLUTANT);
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
xx6=modes(m-4,:);
xx4=sum(modes(2:m-5,:));
xxx=[xx1;xx2;xx3;xx5;xx4;xx6];
innum=5;
midnum=6;
outnum=1;
M=midnum*innum+outnum*midnum+midnum+outnum+midnum*midnum;

inputall=cell(1,6);
outputall=cell(1,6);
for t=1:6
    x1=xxx(t,:);
    X=zeros(9,1668);
    for k=1:9
        X(k,:)=x1(k:1667+k);
    end
    meas=X(1:6,:);
    species=X(7,:);
    [rrelief_idx,weights]=relieff(meas',species',10,'method','regression');
    keep_idx=sort(rrelief_idx(1:5));
    XX=meas(keep_idx,:);
    inputall{t}=XX;
    outputall{t}=X(7,:);
end

P1=cell(1,runs);
P2=cell(1,runs);
P3=cell(1,runs);

parfor run=1:runs
    nntwarn off;
    rng(run);
    p1=zeros(6,168);
    p2=zeros(6,168);
    p3=zeros(6,168);
    for t=1:6
        input=inputall{t};
        output=outputall{t};
        for kk=1:7
            disp(['第',num2str(run),'次运行,第',num2str(t),'个IMF,第',num2str(kk),'个验证周期'])
            input_train=input(:,1+(kk-1)*24:1500+(kk-1)*24);
            output_train=output(:,1+(kk-1)*24:1500+(kk-1)*24);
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

            input_test_1step=input(:,1501+(kk-1)*24:1524+(kk-1)*24);
            pn_test_1step=mapminmax('apply',input_test_1step,inputps_train);
            y_1step=sim(net,pn_test_1step);
            predict_1step=mapminmax('reverse',y_1step,outputps_train)';
            p1(t,1+(kk-1)*24:24+(kk-1)*24)=predict_1step';

            input_test_2step=[input_test_1step(2:end,:);predict_1step'];
            pn_test_2step=mapminmax('apply',input_test_2step,inputps_train);
            y_2step=sim(net,pn_test_2step);
            predict_2step=mapminmax('reverse',y_2step,outputps_train)';
            p2(t,1+(kk-1)*24:24+(kk-1)*24)=predict_2step';

            input_test_3step=[input_test_1step(3:end,:);predict_1step';predict_2step'];
            pn_test_3step=mapminmax('apply',input_test_3step,inputps_train);
            y_3step=sim(net,pn_test_3step);
            predict_3step=mapminmax('reverse',y_3step,outputps_train)';
            p3(t,1+(kk-1)*24:24+(kk-1)*24)=predict_3step';
        end
    end
    P1{run}=p1;
    P2{run}=p2;
    P3{run}=p3;
end

real_1step=x3(1507:1674)';
real_2step=x3(1508:1675)';
real_3step=x3(1509:1676)';

pred_1step=sum(mean(cat(3,P1{:}),3),1);
pred_2step=sum(mean(cat(3,P2{:}),3),1);
pred_3step=sum(mean(cat(3,P3{:}),3),1);

error_1step=pred_1step-real_1step;
error_2step=pred_2step-real_2step;
error_3step=pred_3step-real_3step;

MAE_1step=mean(abs(error_1step));
RMSE_1step=sqrt(mean(error_1step.^2));
MAPE_1step=mean(abs(error_1step./real_1step))*100;
FE_1step=fecompute(error_1step,real_1step);

MAE_2step=mean(abs(error_2step));
RMSE_2step=sqrt(mean(error_2step.^2));
MAPE_2step=mean(abs(error_2step./real_2step))*100;
FE_2step=fecompute(error_2step,real_2step);

MAE_3step=mean(abs(error_3step));
RMSE_3step=sqrt(mean(error_3step.^2));
MAPE_3step=mean(abs(error_3step./real_3step))*100;
FE_3step=fecompute(error_3step,real_3step);

stat=zeros(runs,12);
for k=1:runs
    e1=sum(P1{k},1)-real_1step;
    e2=sum(P2{k},1)-real_2step;
    e3=sum(P3{k},1)-real_3step;
    stat(k,:)=[mean(abs(e1)) sqrt(mean(e1.^2)) mean(abs(e1./real_1step))*100 fecompute(e1,real_1step) ...
               mean(abs(e2)) sqrt(mean(e2.^2)) mean(abs(e2./real_2step))*100 fecompute(e2,real_2step) ...
               mean(abs(e3)) sqrt(mean(e3.^2)) mean(abs(e3./real_3step))*100 fecompute(e3,real_3step)];
end

biao1=[MAE_1step;RMSE_1step;MAPE_1step;FE_1step;MAE_2step;RMSE_2step;MAPE_2step;FE_2step;MAE_3step;RMSE_3step;MAPE_3step;FE_3step]
biao2=[real_1step;pred_1step;real_2step;pred_2step;real_3step;pred_3step];
biao3=[error_1step;error_2step;error_3step];
disp('50次运行的统计量：每两行依次为步长1、2、3的均值与标准差，列依次为MAE、RMSE、MAPE、FE')
biao4=[mean(stat(:,1:4),1);std(stat(:,1:4),0,1);mean(stat(:,5:8),1);std(stat(:,5:8),0,1);mean(stat(:,9:12),1);std(stat(:,9:12),0,1)]
toc

function fe=fecompute(err,real)
ff=-err./real;
ff(ff<-1)=-1;
ff(ff>1)=1;
An=1-abs(ff);
fe=mean(An)*(1-std(An));
end
