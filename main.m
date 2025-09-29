clear;clc;
%% Display Option
fea_plot=1;
opt_plot=1;
%% Model parameter
nelx=360;
nely=60;
element_length=1;
h=1;
%% Model Data
nele=nelx*nely;
nnode=(nelx+1)*(nely+1);
ndofs=nnode*2;
%% Material Parameter
E0=78e3;
Emin=1e-6;
nu=0.3;
rho=2.85e-9;
%% OPT Parameter
objOrder=1;
volfrac=0.5;
q=6;
ramp=@(x,p,Emin) Emin+x(:)./(1+p*(1-x(:)))*(1-Emin);
dramp=@(x,p,Emin) (1-Emin)*(p+1)./(p*x(:)-p-1).^2;
rmin=sqrt(7)*element_length;
ft=2;
tol=0.01;
maxloop=200;
%% FEA Parameter
nEig=objOrder+1;
%% BC
fixeddofs=[1:2*(nely+1),2*nelx*(nely+1)+1:2*(nelx+1)*(nely+1)];
alldofs=1:2*(nely+1)*(nelx+1);
freedofs=setdiff(alldofs,fixeddofs);
%% Element Matrix Prepare
A11=[12  3 -6 -3;  3 12  3  0; -6  3 12 -3; -3  0 -3 12];
A12=[-6 -3  0  3; -3 -6 -3 -6;  0 -3 -6  3;  3 -6  3 -6];
B11=[-4  3 -2  9;  3 -4 -9  4; -2 -9 -4 -3;  9  4 -3 -4];
B12=[ 2 -3  4 -9; -3  2  9 -2;  4  9  2  3; -9 -2  3  2];
KE=(h)/(1-nu^2)/24*([A11 A12;A12' A11]+nu*[B11 B12;B12' B11]); 
ME=element_length*element_length*h*rho/4*eye(8); 
%% Lumped Mass
lumpdofs=(nely+1)*(nelx+1):(nely+1)*(nelx+1)+1;
LumpMass=rho*nele*0.5;
M0=sparse(lumpdofs,lumpdofs,LumpMass,ndofs,ndofs);
%% Element Reflect
nodenrs=reshape(1:(1+nelx)*(1+nely),1+nely,1+nelx);
edofVec=reshape(2*nodenrs(1:end-1,1:end-1)+1,nelx*nely,1);
edofMat=repmat(edofVec,1,8)+repmat([0 1 2*nely+[2 3 0 1] -2 -1],nelx*nely,1);
iK=reshape(kron(edofMat,ones(8,1))',64*nelx*nely,1);                     
jK=reshape(kron(edofMat,ones(1,8))',64*nelx*nely,1);
%% Prepare Filter
[Hs,H]=prepare_filter(rmin,nelx,nely);
%% Initialize Iteraiton
x=repmat(volfrac,nele,1);
xPhys=x;
loop=0;
change=1;
V=zeros(2*(nely+1)*(nelx+1),nEig);
eigVec=rand(length(freedofs),1);
while change > tol && loop < maxloop
    tic;
    loop=loop+1;
    %% Assemble Global Matrix
    sK=reshape(E0.*KE(:)*ramp(xPhys(:),q,Emin)',64*nelx*nely,1);
    sM=reshape(ME(:)*xPhys(:)',64*nelx*nely,1);
    K=sparse(iK,jK,sK);K=(K+K')/2;
    M=sparse(iK,jK,sM);M=(M+M')/2;
    M=M+M0;
    %% Modal Analysis
    [eigVec,eig]=eigs(K(freedofs,freedofs),M(freedofs,freedofs),nEig,'sm');
    V(freedofs,:)=eigVec; eig=diag(eig);
    %% Displacement Plot
    if(fea_plot==1)
        for i = 1:nEig
            figure(i);
            subplot(2,1,1); Ux = reshape(V(1:2:end,i), nely+1, nelx+1); surf(Ux); title('X displacement'); colormap(jet); colorbar; axis equal; view(2);
            subplot(2,1,2); Uy = reshape(V(2:2:end,i), nely+1, nelx+1); surf(Uy); title('Y displacement'); colormap(jet); colorbar; axis equal; view(2);
        end
    end
    %% Calculate Objective&Sensitivity
    V1=V(:,objOrder);
    M_df=reshape(sum((V1(edofMat)*ME).*V1(edofMat),2),nele,1);
    K_df=E0.*dramp(xPhys(:),q,Emin).*reshape(sum((V1(edofMat)*KE).*V1(edofMat),2),nele,1);
    obj=sqrt(eig(objOrder));
    dobj=0.5/eig(objOrder)^(1/2)*(K_df-eig(objOrder)*M_df);
    dv=ones(nele,1)/(nely*nelx);
    %% Normalization
    if loop==1
        obj0=obj;                                                      
        obj=1;                                                            
    else
        obj=obj/obj0;
    end 
    dobj=dobj/obj0; 
    %% Maximise by  Adding Negetive
    % Add "-" after normalization, which is like a weight
    obj=-obj; dobj=-dobj;
    %% Filter Sensitivity
    if ft==1
        dobj(:)=H*(x(:).*dobj(:))./Hs./max(1e-3,x(:));                   
    elseif ft==2
        dobj(:)=H*(dobj(:)./Hs);
        dv(:)=H*(dv(:)./Hs);
    end
    %% MMA Update Parameter
    xval=x(:);
    xmin=0.001*ones(nele,1);
    xmax=ones(nele,1);
    if loop==1
        low=xmin;upp=xmax;
        xold1=xval;xold2=xval;
    end
    df0dx=dobj;
    m=1;
    fval=(mean(x(:))-volfrac);
    dfdx=dv(:)';
    a0=1;aa=zeros(m,1);mmad=zeros(m,1);cc=ones(m,1)*10;d=zeros(m,1);
    [xmma,~,~,~,~,~,~,~,~,low,upp]=mmasub(m,nely*nelx,loop,xval,xmin,xmax,xold1,xold2,obj,df0dx,fval,dfdx,low,upp,a0,aa,cc,d);
    xnew=reshape(xmma,nely,nelx);
    %% Filter Design Variables
    if ft==1
        xPhys=xnew;
    elseif ft==2
        xPhys(:)=(H*xnew(:))./Hs;
    end
    %% Update Design Variables
    xold2=xold1;
    xold1=xval;
    change=max(abs(xnew(:)-x(:)));
    x=xnew;
    %% Output
    if(opt_plot==1)
        figure(nEig+1);
        colormap(gray); imagesc(1-reshape(xmma,nely,nelx)); caxis([0 1]); axis equal; axis off; drawnow;
    end
    elapsedTime=toc;
    fprintf(' It.:%-3i Obj.:%-11.4f Vol.:%-7.3f ch.:%-7.3f time: %-6.2f s\n',loop,obj,mean(xPhys(:)),change,elapsedTime);
end

function [Hs,H]=prepare_filter(rmin,nelx,nely)
    iH=ones(nelx*nely*(2*(ceil(rmin)-1)+1)^2,1);
    jH=ones(size(iH));
    sH=zeros(size(iH));
    k=0;
    for i1=1:nelx
        for j1=1:nely
            e1=(i1-1)*nely+j1;
            for i2=max(i1-(ceil(rmin)-1),1):min(i1+(ceil(rmin)-1),nelx)
                for j2=max(j1-(ceil(rmin)-1),1):min(j1+(ceil(rmin)-1),nely)
                    e2=(i2-1)*nely+j2;
                    k=k+1;
                    iH(k)=e1;
                    jH(k)=e2;
                    sH(k)=max(0,rmin-sqrt((i1-i2)^2+(j1-j2)^2));
                end
            end
        end
    end
    H=sparse(iH,jH,sH);
    Hs=sum(H,2);
end