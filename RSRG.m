%All 2s converging from both sides??

clear all;
%rng(5)
global state N rulesJ rulesP singletLt;
N=100000;%100000?
rulesJ=importdata("rulesJ.txt");
rulesP=importdata("rulesP.txt");
%labelling of ith cell different (left vs right included) from notebook

%PREPROCESSING
state=2*ones(N,4);%morphing the distribution%floor(rand(N,3)-0)+2;;%adjust initial type, maybe random distributions?
%state(:,2)=lognrnd(3,0.5,N,1);%random();%type of distribution also affects behaviour– uniform random gave mostly disconnected pieces
%state(:,3)=lognrnd(3,0.2,N,1);%random();%storing p_i, not p_i/2%Which mean is greater and potentially even standard deviations affect behaviour
Omega=10^(-5);%-20
Gamma=-log(Omega);
zeta=exprnd(Gamma,[2*N,1]);
ci=Omega*exp(-zeta);

value1 = Omega;
value2 = 0.1*Omega;
twoval=rand(N,1);
state(:,2)=1*ci(1:N)+0*1e-5;%value1 * (twoval < 0.5) + value2 * (twoval >= 0.5);
twoval=rand(N,1);
state(:,3)=0*rand(N,1)+1*16*ci(N+1:2*N)/7;%value1 * (twoval < 0.5) + value2 * (twoval >= 0.5);
state(:,4)=1:N;


%unstable b/w all 0s p and not?
%Clearly tell if same fixed point
%write order parameter tuning transition to all 2s from others


%state(:, )
stateDiagnose=state;
singletLt=[];

% N=4;
% state=2*ones(N,4);
% state(1:4,2)=[0.01 0.02 0.02 0.01];
% state(1:4,3)=[0 0 0 0];
% state(1:4,4)=1:N;

%PROCESSING
iter=0;
gammas=[];
fgammas=[];
ferrs=[];
ggammas=[];
gerrs=[];
pstds=[];

while iter<60000 %|| size(state,1)>0 %45000 not 50
    %disp(max(state(:,3)))
    if mod(iter,100)==0
        iter
        ciF=[state(:,2);7*state(:,3)/16];
        OmegaF=max(ciF);
        zetaF=log(OmegaF)-log(ciF);
        GammaF=-log(OmegaF);
        gammas=[gammas;GammaF];
        [h1, edges1] = histcounts(zetaF(1:end/2),'Normalization', 'pdf','BinMethod','fd');
        centres1=(edges1(1:end-1) + edges1(2:end)) / 2;
        [h2, edges2] = histcounts(zetaF(end/2+1:end),'Normalization', 'pdf','BinMethod','fd');
        centres2=(edges2(1:end-1) + edges2(2:end)) / 2;
        try
            model1=fit(centres1(1:ceil(size(h1,2)*2/3))',h1(1:ceil(size(h1,2)*2/3))','exp1');
            model2=fit(centres2(1:ceil(size(h2,2)*2/3))',h2(1:ceil(size(h2,2)*2/3))','exp1');
            coeffs1=coeffvalues(model1);
            confs1=confint(model1);
            coeffs2=coeffvalues(model2);
            confs2=confint(model2);
            fcomp=(coeffs1(1)-coeffs1(2))/2;
            fgammas=[fgammas;fcomp];
            errf=max([abs((coeffs1(1)+coeffs1(2))/2),(confs1(2,1)-confs1(1,1))/2,(confs1(2,2)-confs1(1,2))/2]);
            ferrs=[ferrs;errf];
            gcomp=(coeffs2(1)-coeffs2(2))/2;
            ggammas=[ggammas;gcomp];
            errg=max([abs((coeffs2(1)+coeffs2(2))/2),(confs2(2,1)-confs2(1,1))/2,(confs2(2,2)-confs2(1,2))/2]);
            gerrs=[gerrs;errg];
        catch
            warning('Could not fit');
        end
        pstds=[pstds;std(h2)];
    end
    MasterDecimate();
    iter=iter+1;
end

%POSTPROCESSING
ciF=[state(:,2);7*state(:,3)/16];
ciI=[stateDiagnose(:,2);7*stateDiagnose(:,3)/16];
OmegaF=max(ciF);
zetaF=log(OmegaF)-log(ciF);
zetaI=log(max(ciI))-log(ciI);
GammaF=-log(OmegaF);%How can OmegaF be larger
%h=hist(zetaF(1:end));%CHANGE THIS FOR 2s%IMAG TROUBLE!!!
[h, edges] = histcounts(zetaF(1:end),'Normalization', 'pdf','BinMethod','fd');%'numBins',15 this??
centres=(edges(1:end-1) + edges(2:end)) / 2;
%h1=hist(real(zetaF(1:end/2)));
[h1, edges1] = histcounts(zetaF(1:end/2),'Normalization', 'pdf','BinMethod','fd');
centres1=(edges1(1:end-1) + edges1(2:end)) / 2;
%h2=hist(real(zetaF(end/2+1:end)));
[h2, edges2] = histcounts(zetaF(end/2+1:end),'Normalization', 'pdf','BinMethod','fd');
centres2=(edges2(1:end-1) + edges2(2:end)) / 2;

%hI=hist(zetaI(1:end));
[hI, edgesI] = histcounts(zetaI(1:end),'Normalization', 'pdf','BinMethod','fd');
centresI=(edgesI(1:end-1) + edgesI(2:end)) / 2;
%h1I=hist(real(zetaI(1:end/2)));
[h1I, edges1I] = histcounts(zetaI(1:end/2),'Normalization', 'pdf','BinMethod','fd');
centres1I=(edges1I(1:end-1) + edges1I(2:end)) / 2;
%h2I=hist(real(zetaI(end/2+1:end)));
[h2I, edges2I] = histcounts(zetaI(end/2+1:end),'Normalization', 'pdf','BinMethod','fd');
centres2I=(edges2I(1:end-1) + edges2I(2:end)) / 2;

[hJ, edgesJ] = histcounts(state(:,2),'Normalization', 'pdf','BinMethod','fd');
centresJ=(edgesJ(1:end-1) + edgesJ(2:end)) / 2;
[hp, edgesp] = histcounts(state(:,3),'Normalization', 'pdf','BinMethod','fd');
centresp=(edgesp(1:end-1) + edgesp(2:end)) / 2;

%plot(centres,GammaF*log(GammaF*h),'x');
%polyfit(centres1(1:50),GammaF*log(GammaF*h1(1:50)),1);
%polyfit(centres1I(1:100),Gamma*log(Gamma*h1I(1:100)),1)

%Initial prob dist plot?
%Recheck fixed points
%Analytically analyse deviant behaviour?

%plot((gammas(1:end-1)+gammas(2:end))/2,-(fgammas(2:end)-fgammas(1:end-1))./((gammas(2:end)-gammas(1:end-1)).*(fgammas(1:end-1)+fgammas(2:end))/2)-(fgammas(1:end-1)+fgammas(2:end))/2,'x')

%FUNCTIONS
function out=MaxJP()
global state;
[maxJ,indJ]=max(state(:,2));
[maxP,indP]=max(state(:,3));
if(maxJ>7*maxP/16)%HERE, /2
    out=[0,maxJ,indJ];
else
    out=[1,maxP,indP];
end
%disp(string(out(2))+"Hi")
end

function out=MasterDecimate()
global iter;
temp=MaxJP();
if temp(1)==0
    disp(['J'])
    DecimateJ(temp(3))
elseif temp(1)==1
    disp(['p'])
    DecimateP(temp(3))
end
end

function out=left(i)
global state;
out=i-1;
if out==0
    out=size(state,1);
end
end


function out=right(i)
global state;
out=i+1;
if out==size(state,1)+1
    out=1;
end
end

function DecimateJ(i)%left(i)|i|right(i)
global state rulesJ singletLt N;
if(state(left(i),1)~=-1 && state(right(i),1)~=-1 && state(i,1)~=-1)%assuming state(i)~=-1 since large=nonzero J
    indRule=base2dec(string(state(left(i),1)*100+state(i,1)*10+state(right(i),1)),5)+1;
    singletLt=[singletLt;[min(abs(state(i,4)-state(left(i),4)),state(i,4)-state(left(i),4)+N),state(i,1)]];
    state(i,1)=rulesJ(indRule,1);
    state(i,3)=state(right(i),3)+1*2*rulesJ(indRule,4)*state(right(i),2)^2/state(i,2);%RECTIFY
    state(i,4)=state(right(i),4);
    state(left(left(i)),3)=state(left(left(i)),3)+1*2*rulesJ(indRule,3)*state(left(i),2)^2/state(i,2);%RECTIFY
    state(i,2)=rulesJ(indRule,2)*state(left(i),2)*state(right(i),2)/state(i,2);
elseif(state(left(i),1)==-1 && state(right(i),1)~=-1 && state(i,1)~=-1)
    indRule=base2dec(string(100+state(i,1)*10+state(right(i),1)),5)+1;
    singletLt=[singletLt;[min(abs(state(i,4)-state(left(i),4)),state(i,4)-state(left(i),4)+N),state(i,1)]];
    state(i,1)=-1;
    state(i,3)=state(right(i),3)+2*rulesJ(indRule,4)*state(right(i),2)^2/state(i,2);
    state(i,4)=state(right(i),4);
    state(i,2)=0;
elseif(state(left(i),1)~=-1 && state(right(i),1)==-1 && state(i,1)~=-1)
    %disp(state(left(i),1)*100+state(i,1)*10+1)
    indRule=base2dec(string(state(left(i),1)*100+state(i,1)*10+1),5)+1;
    singletLt=[singletLt;[min(abs(state(i,4)-state(left(i),4)),state(i,4)-state(left(i),4)+N),state(i,1)]];
    state(i,1)=-1;
    state(left(left(i)),3)=state(left(left(i)),3)+2*rulesJ(indRule,3)*state(left(i),2)^2/state(i,2);
    state(i,4)=state(right(i),4);
    state(i,2)=0;
    state(i,3)=state(right(i),3);

elseif (state(left(i),1)==-1 && state(right(i),1)==-1 && state(i,1)~=-1)
    singletLt=[singletLt;[min(abs(state(i,4)-state(left(i),4)),state(i,4)-state(left(i),4)+N),state(i,1)]];
    state(i,1)=-1;
    state(i,3)=state(right(i),3);
    state(i,4)=state(right(i),4);
    state(i,2)=0;
else
    %do something
end
state(right(i),:)=[];
state(left(i),:)=[];
%disp(state(i,1))%THIS STILL NEEDS TO BE DONE
end




function DecimateP(i)%i|right(i)
global state rulesP singletLt;
if(state(i,1)~=-1 && state(right(i),1)~=-1)
    indRule=base2dec(string(state(i,1)*10+state(right(i),1)),5)+1;
    temp=zeros(1,3);
    temp(i,1)=rulesP(indRule,1);
    temp(i,2)=rulesP(indRule,2)*state(i,2)*state(right(i),2)/state(i,3);
    temp(i,3)=state(right(i),3)+1*2*rulesP(indRule,4)*state(right(i),2)^2/state(i,3);%RECTIFY
    state(left(i),3)=state(left(i),3)+1*2*rulesP(indRule,3)*state(i,2)^2/state(i,3);%RECTIFY
    state(i,1:3)=temp(i,1:3);
    state(i,4)=state(right(i),4);
elseif(state(i,1)==-1 && state(right(i),1)~=-1)
    indRule=base2dec(string(state(right(i),1)),5)+1;
    temp=zeros(1,3);
    temp(i,1)=-1;
    temp(i,2)=0;
    temp(i,3)=state(right(i),3)+2*rulesP(indRule,4)*state(right(i),2)^2/state(i,3);
    state(left(i),3)=state(left(i),3)+2*rulesP(indRule,3)*state(i,2)^2/state(i,3);
    state(i,1:3)=temp(i,1:3);
    state(i,4)=state(right(i),4);
elseif(state(i,1)~=-1 && state(right(i),1)==-1)
    indRule=base2dec(string(10*state(i,1)),5)+1;
    temp=zeros(1,3);
    temp(i,1)=-1;
    temp(i,2)=0;
    temp(i,3)=state(right(i),3)+2*rulesP(indRule,4)*state(right(i),2)^2/state(i,3);
    state(left(i),3)=state(left(i),3)+2*rulesP(indRule,3)*state(i,2)^2/state(i,3);
    state(i,1:3)=temp(i,1:3);
    state(i,4)=state(right(i),4);
else
    state(i,1)=-1;
    state(i,2)=0;
    state(i,3)=state(right(i),3);
    state(i,4)=state(right(i),4);
end
state(right(i),:)=[];
singletLt=[singletLt;[0,-1]];
end