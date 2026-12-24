function [globalpres,globalpos]=awdosca_youhua(innum,midnum,outnum,inputn_train,outputn_train,M)


param.popsize = 20;
param.npar = M;
param.maxit = 200;
maxV = 0.3;
posMin = -2;
posMax = 2;

rec.arx = rand(4,param.popsize);


pos = 2*(rand(param.popsize,param.npar)-0.5);
vel = maxV * 2 * (rand(param.popsize,param.npar)-0.5);

for K=1:param.popsize,
		pres(K,:) = fun(pos(K,:),innum,midnum,outnum,inputn_train,outputn_train);
end
 disp(['迭代次数：',num2str(1)])
[globalpres,indx] = min(pres);
globalpos = pos(indx,:);
globalpres

[sorted_pres rank_ind] = sort(pres);
keepglob(1) = globalpres;

iter = 1;
for ij = 2:param.maxit,
    disp(['迭代次数：',num2str(ij)])
    	for i=1:param.popsize
		a = randperm(param.npar);
    		velot(i,:) = vel(i,a);
        	vel(i,:) = (1-rec.arx(1,i))*vel(i,:)-(rec.arx(2,i)*pos(i,:))+ ...
				    abs(1-1/rank_ind(i))*((globalpos-pos(i,:)).*rec.arx(3,i))+ ...
				    (rec.arx(4,i)*velot(i,:)/rank_ind(i));
        end

        vel = min(vel, maxV);
        vel = max(vel, -maxV);
    	pos = pos + vel;
        pos = min(pos, posMax);
        pos = max(pos, posMin);

		for K=1:param.popsize,
			pres(K,:) = fun(pos(K,:),innum,midnum,outnum,inputn_train,outputn_train);
		end

        [rec] = purecmaes_wdo(ij,rec,param.popsize,pres);

    	[minpres,indx] = min(pres);
    	minpos = pos(indx,:);
    	[sorted_pres rank_ind] = sort(pres);
      b=2;
      r1=b-ij*(b/param.maxit);
      x=pos;
      for i=1:param.popsize
          for j=1:param.npar
              r2=rand()*(2*pi);
              r3=2*rand();
              r4=rand();
              if(r4<0.5)
                  x(i,j)=x(i,j)+(r1*sin(r2)*abs(r3*globalpos(j)-x(i,j)));
              else
                  x(i,j)=x(i,j)+(r1*cos(r2)*abs(r3*globalpos(j)-x(i,j)));
              end
          end
          x(i,:)=BoundrayCheck(x(i,:),posMax,posMin,M);
      end
      for i=1:param.popsize
           pres1(i,:)=fun(x(i,:),innum,midnum,outnum,inputn_train,outputn_train);
      end
    	[minpres1,indx1] = min(pres1);
    	minpos1 = x(indx1,:);

        if minpres1<minpres
            minpres=minpres1;
            minpos=minpos1;
            [sorted_pres rank_ind] = sort(pres1);
        end



    	better = minpres < globalpres;
    	if better
        		globalpres = minpres;
        		globalpos = minpos;
        end
        globalpres
end

end
function x=BoundrayCheck(x,ub,lb,dim)
for i=1:size(x,1)
    for j=1:dim
        if x(i,j)>ub
            x(i,j)=ub;
        end
        if x(i,j)<lb
            x(i,j)=lb;
        end
    end
end
end

function E=fun(x,innum,midnum,outnum,inputn_train,outputn_train)
x=x';
w1=reshape(x(1:midnum*innum),midnum,innum);
w2=reshape(x(midnum*innum+1:midnum*innum+outnum*midnum),outnum,midnum);
w3=reshape(x(midnum*innum+outnum*midnum+midnum+outnum+1:end),midnum,midnum);
b1=reshape(x(midnum*innum+outnum*midnum+1:midnum*innum+outnum*midnum+midnum),midnum,1);
b2=reshape(x(midnum*innum+outnum*midnum+midnum+1:midnum*innum+outnum*midnum+midnum+outnum),outnum,1);
net=newelm([-1 1;-1 1;-1 1;-1 1;-1 1],[6,1],{'tansig','purelin'});
net.iw{1,1}=w1;
net.lw{2,1}=w2;
net.lw{1,1}=w3;
net.b{1}=b1;
net.b{2}=b2;
y=sim(net,inputn_train);
bias=abs(mean(y)-mean(outputn_train));
variance=var(y);
E=0.5*bias+0.5*variance;
end

function [rec] = purecmaes_wdo(counteval,rec,npop,pressure)

if counteval==2
    rec.N = 4;
    rec.xmean = rand(rec.N,1);
    rec.sigma = 0.5;

    rec.lambda = npop;
    rec.mu = rec.lambda/2;
    rec.weights = log(rec.mu+1/2)-log(1:rec.mu)';
    rec.mu = floor(rec.mu);
    rec.weights = rec.weights/sum(rec.weights);
    rec.mueff=sum(rec.weights)^2/sum(rec.weights.^2);

    rec.cc = (4 + rec.mueff/rec.N) / (rec.N+4 + 2*rec.mueff/rec.N);
    rec.cs = (rec.mueff+2) / (rec.N+rec.mueff+5);
    rec.c1 = 2 / ((rec.N+1.3)^2+rec.mueff);
    rec.cmu = min(1-rec.c1, 2 * (rec.mueff-2+1/rec.mueff) / ((rec.N+2)^2+rec.mueff));
    rec.damps = 1 + 2*max(0, sqrt((rec.mueff-1)/(rec.N+1))-1) + rec.cs;
    rec.pc = zeros(rec.N,1);
    rec.ps = zeros(rec.N,1);
    rec.B = eye(rec.N,rec.N);
    rec.D = ones(rec.N,1);
    rec.C = rec.B * diag(rec.D.^2) * rec.B';
    rec.invsqrtC = rec.B * diag(rec.D.^-1) * rec.B';
    rec.eigeneval = 0;
    rec.chiN=rec.N^0.5*(1-1/(4*rec.N)+1/(21*rec.N^2));
end

    rec.arfitness = pressure';

    [rec.arfitness, rec.arindex] = sort(rec.arfitness);
    rec.xold = rec.xmean;
    rec.xmean = rec.arx(:,rec.arindex(1:rec.mu)) * rec.weights;

    rec.ps = (1-rec.cs) * rec.ps ...
          + sqrt(rec.cs*(2-rec.cs)*rec.mueff) * rec.invsqrtC * (rec.xmean-rec.xold) / rec.sigma;
    rec.hsig = sum(rec.ps.^2)/(1-(1-rec.cs)^(2*counteval/rec.lambda))/rec.N < 2 + 4/(rec.N+1);
    rec.pc = (1-rec.cc) * rec.pc ...
          + rec.hsig * sqrt(rec.cc*(2-rec.cc)*rec.mueff) * (rec.xmean-rec.xold) / rec.sigma;

    rec.artmp = (1/rec.sigma) * (rec.arx(:,rec.arindex(1:rec.mu)) - repmat(rec.xold,1,rec.mu));
    rec.C = (1-rec.c1-rec.cmu) * rec.C ...
         + rec.c1 * (rec.pc * rec.pc' ...
                 + (1-rec.hsig) * rec.cc*(2-rec.cc) * rec.C) ...
         + rec.cmu * rec.artmp * diag(rec.weights) * rec.artmp';

    rec.sigma = rec.sigma * exp((rec.cs/rec.damps)*(norm(rec.ps)/rec.chiN - 1));

    if counteval - rec.eigeneval > rec.lambda/(rec.c1+rec.cmu)/rec.N/10
      rec.eigeneval = counteval;
      rec.C = triu(rec.C) + triu(rec.C,1)';
      [rec.B,rec.D] = eig(rec.C);
      rec.D = sqrt(diag(rec.D));
      rec.invsqrtC = rec.B * diag(rec.D.^-1) * rec.B';
    end

    for k=1:rec.lambda,
        rec.arx(:,k) = rec.xmean + rec.sigma * rec.B * (rec.D .* randn(rec.N,1));
    end

end




