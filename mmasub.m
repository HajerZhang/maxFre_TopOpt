function [xmma,ymma,zmma,lam,xsi,eta,mu,zet,s,low,upp]=...
mmasub(m,n,iter,xval,xmin,xmax,xold1,xold2, ...
f0val,df0dx,fval,dfdx,low,upp,a0,a,c,d)
    epsimin=10^(-7);
    raa0=0.00001;
    move=1.0;
    albefa=0.1; asyinit=0.5; asyincr=1.2; asydecr=0.7;
    eeen=ones(n,1); eeem=ones(m,1); zeron=zeros(n,1);
	if iter < 2.5
        low=xval-asyinit*(xmax-xmin); upp=xval+asyinit*(xmax-xmin);
    else
        zzz=(xval-xold1).*(xold1-xold2);
        factor=eeen; factor(find(zzz > 0))=asyincr; factor(find(zzz < 0))=asydecr;
        low=xval-factor.*(xold1-low); upp=xval+factor.*(upp-xold1);
        lowmin=xval-10*(xmax-xmin); lowmax=xval-0.01*(xmax-xmin);
        uppmin=xval+0.01*(xmax-xmin);uppmax=xval+10*(xmax-xmin);
        low=max(low,lowmin); low=min(low,lowmax);
        upp=min(upp,uppmax); upp=max(upp,uppmin);
    end
    zzz1=low+albefa*(xval-low); zzz2=xval-move*(xmax-xmin); zzz=max(zzz1,zzz2); alfa=max(zzz,xmin);
    zzz1=upp-albefa*(upp-xval); zzz2=xval+move*(xmax-xmin); zzz=min(zzz1,zzz2); beta=min(zzz,xmax);
    xmami=xmax-xmin; xmamieps=0.00001*eeen; xmami=max(xmami,xmamieps); xmamiinv=eeen./xmami;
    ux1=upp-xval; ux2=ux1.*ux1;
    xl1=xval-low; xl2=xl1.*xl1;
    uxinv=eeen./ux1; xlinv=eeen./xl1;

    p0=zeron; q0=zeron;
    p0=max(df0dx,0); q0=max(-df0dx,0);
    pq0=0.001*(p0+q0)+raa0*xmamiinv;
    p0=p0+pq0; q0=q0+pq0;
    p0=p0.*ux2; q0=q0.*xl2;
    P=sparse(m,n); Q=sparse(m,n);
    P=max(dfdx,0); Q=max(-dfdx,0);
    PQ=0.001*(P+Q)+raa0*eeem*xmamiinv';
    P=P+PQ; Q=Q+PQ;
    P=P*spdiags(ux2,0,n,n); Q=Q*spdiags(xl2,0,n,n);
    b=P*uxinv+Q*xlinv-fval ;
    [xmma,ymma,zmma,lam,xsi,eta,mu,zet,s]=...
    subsolv(m,n,epsimin,low,upp,alfa,beta,p0,q0,P,Q,a0,a,b,c,d);
end