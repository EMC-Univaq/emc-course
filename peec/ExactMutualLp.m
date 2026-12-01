function [Lp]=ExactMutualLp(barra1,barra2,vers1,vers2)
%EXACTMUTUALLP  Mutual partial inductance between two rectangular conductors
%   (closed-form expression of C. Hoer and C. Love, "Exact inductance
%   equations for rectangular conductors with applications to more
%   complicated geometries", J. Res. NBS, 1965).
%   Works only for parallelepipeds with edges along the x, y, z axes.
%
%   barra1, barra2   the 8 vertices (x y z) of the two conductors, in a row
%   vers1, vers2     unit vectors of the two currents (along one of the axes)
%
%   Orthogonal currents give Lp = 0.

global mu0

% coordinates of the vertices of conductor 1 and its extreme values along x, y, z
ascisse1=[barra1(1);barra1(4);barra1(7);barra1(10);barra1(13);barra1(16);barra1(19);barra1(22)];
ordinate1=[barra1(2);barra1(5);barra1(8);barra1(11);barra1(14);barra1(17);barra1(20);barra1(23)];
quote1=[barra1(3);barra1(6);barra1(9);barra1(12);barra1(15);barra1(18);barra1(21);barra1(24)];

esxi(1)=barra1(1); app=find(abs(ascisse1-barra1(1))>1e-12);  esxi(2)=ascisse1(app(1));
esyi(1)=barra1(2); app=find(abs(ordinate1-barra1(2))>1e-12); esyi(2)=ordinate1(app(1));
eszi(1)=barra1(3); app=find(abs(quote1-barra1(3))>1e-12);    eszi(2)=quote1(app(1));

% the same for conductor 2
ascisse2=[barra2(1);barra2(4);barra2(7);barra2(10);barra2(13);barra2(16);barra2(19);barra2(22)];
ordinate2=[barra2(2);barra2(5);barra2(8);barra2(11);barra2(14);barra2(17);barra2(20);barra2(23)];
quote2=[barra2(3);barra2(6);barra2(9);barra2(12);barra2(15);barra2(18);barra2(21);barra2(24)];

esxj(1)=barra2(1); app=find(abs(ascisse2-barra2(1))>1e-12);  esxj(2)=ascisse2(app(1));
esyj(1)=barra2(2); app=find(abs(ordinate2-barra2(2))>1e-12);  esyj(2)=ordinate2(app(1));
eszj(1)=barra2(3); app=find(abs(quote2-barra2(3))>1e-12);  eszj(2)=quote2(app(1));

% edge lengths of the two conductors
dlix=norm(barra1(4:6)-barra1(1:3),2);
dliy=norm(barra1(7:9)-barra1(1:3),2);
dliz=norm(barra1(13:15)-barra1(1:3),2);

dljx=norm(barra2(4:6)-barra2(1:3),2);
dljy=norm(barra2(7:9)-barra2(1:3),2);
dljz=norm(barra2(13:15)-barra2(1:3),2);

dli=[dlix,dliy,dliz];
dlj=[dljx,dljy,dljz];

% orthogonal currents: the mutual partial inductance is zero
if (abs(dot(vers1,vers2))~=1)
    Lp=0;
    return
else
    ctet=dot(vers1,vers2);
end

% Dimensions of the two cells: l along the current, w and t across it
kci=find(abs(vers1)>1e-12);
kcj=find(abs(vers2)>1e-12);

if (length(kci)>1||length(kcj)>1)
    disp('The current direction must be along one of the axes');
    return
end;

if (kci==1)
    lil=dlix;
    wil=dliy;
    til=dliz;
elseif (kci==2),
    lil=dliy;
    wil=dlix;
    til=dliz;
else
    lil=dliz;
    wil=dlix;
    til=dliy;
end;
Sil=wil*til;

if (kcj==1)
    ljl=dljx;
    wjl=dljy;
    tjl=dljz;
elseif (kcj==2),
    ljl=dljy;
    wjl=dljx;
    tjl=dljz;
else
    ljl=dljz;
    wjl=dljx;
    tjl=dljy;
end;
Sjl=wjl*tjl;

dil=sqrt(lil^2+wil^2+til^2);
djl=sqrt(ljl^2+wjl^2+tjl^2);

% differences between the extreme coordinates of the two conductors
for m=1:2
    for n=1:2
        dx(m,n)=esxj(m)-esxi(n);
        dy(m,n)=esyj(m)-esyi(n);
        dz(m,n)=eszj(m)-eszi(n);
    end
end

% The small epsreg avoids 0/0 and log(0) when some of the differences vanish
% (Hoer and Love: the corresponding atan and log terms are zero); it makes
% the result very slightly non-symmetric, which is why the calling routine
% imposes the symmetry of the matrix.
epsreg=1e-40;
Lp=0;
for m=1:2
    for n=1:2
        for h=1:2
            for k=1:2
                for p=1:2
                    for q=1:2
                        delta=sqrt(dx(m,n)^2+dy(h,k)^2+dz(p,q)^2);
                        app1=((dy(h,k)^2*dz(p,q)^2)/4-(dy(h,k)^4)/24-(dz(p,q)^4)/24)*dx(m,n)*log((dx(m,n)+delta+epsreg)/(epsreg+sqrt(dy(h,k)^2+dz(p,q)^2)));
                        app2=((dx(m,n)^2*dz(p,q)^2)/4-(dx(m,n)^4)/24-(dz(p,q)^4)/24)*dy(h,k)*log((dy(h,k)+delta+epsreg)/(epsreg+sqrt(dx(m,n)^2+dz(p,q)^2)));
                        app3=((dx(m,n)^2*dy(h,k)^2)/4-(dx(m,n)^4)/24-(dy(h,k)^4)/24)*dz(p,q)*log((dz(p,q)+delta+epsreg)/(epsreg+sqrt(dx(m,n)^2+dy(h,k)^2)));
                        app4=((1/60)*(dx(m,n)^4+dy(h,k)^4+dz(p,q)^4-3*dx(m,n)^2*dy(h,k)^2-3*dy(h,k)^2*dz(p,q)^2-3*dz(p,q)^2*dx(m,n)^2)*delta);
                        app5=-((dx(m,n)*dy(h,k)*(dz(p,q)^3))/6)*atan((dx(m,n)*dy(h,k)+epsreg)/(0+dz(p,q)*delta));
                        app6=-((dx(m,n)*(dy(h,k)^3)*dz(p,q))/6)*atan((dx(m,n)*dz(p,q)+epsreg)/(0+dy(h,k)*delta));
                        app7=-(((dx(m,n)^3)*dy(h,k)*dz(p,q))/6)*atan((dy(h,k)*dz(p,q)+epsreg)/(0+dx(m,n)*delta));
                        Lp=Lp+mu0*ctet*(-1)^(m+n+h+k+p+q+1)/(4*pi*Sil*Sjl)*(app1+app2+app3+app4+app5+app6+app7);
                    end
                end
            end
        end
    end
end
