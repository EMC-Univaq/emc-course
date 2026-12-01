function disegna_patches_ind(Patches,intens)
%DISEGNA_PATCHES_IND  3D view of the elementary parallelepipeds.
%   PATCHES has one row per cell with the 8 vertices (x y z of each);
%   INTENS (optional) is a colour intensity per cell.

for k=1:size(Patches,1)
    Vertices(k,1,1:3)=Patches(k,1:3);
    Vertices(k,2,1:3)=Patches(k,4:6);
    Vertices(k,4,1:3)=Patches(k,7:9);
    Vertices(k,3,1:3)=Patches(k,10:12);
    Vertices(k,5,1:3)=Patches(k,13:15);
    Vertices(k,6,1:3)=Patches(k,16:18);
    Vertices(k,8,1:3)=Patches(k,19:21);
    Vertices(k,7,1:3)=Patches(k,22:24);
end
for k=1:size(Patches,1)
    Faces(k,1,:)=[1 2 6 5];
    Faces(k,2,:)=[2 3 7 6];
    Faces(k,3,:)=[3 4 8 7];
    Faces(k,4,:)=[4 1 5 8];
    Faces(k,5,:)=[1 2 3 4];
    Faces(k,6,:)=[5 6 7 8];
end

hold on;
for k=1:size(Patches,1)
    vertices=reshape(Vertices(k,:,:),8,3);
    faces=reshape(Faces(k,:,:),6,4);
    patch('vertices',vertices,'Faces',faces,'FaceVertexCData',hsv(6),'FaceColor','flat');
end
xlabel('$\mathrm{x\ [m]}$','Interpreter','latex','fontsize',14)
ylabel('$\mathrm{y\ [m]}$','Interpreter','latex','fontsize',14)
zlabel('$\mathrm{z\ [m]}$','Interpreter','latex','fontsize',14)
set(gca,'FontName','Times New Roman');
set(gca,'fontsize',14);
set(gca,'TickLabelInterpreter','latex');
colormap(gray)
hold off

if nargin>=2
    % faces coloured with the intensity of each cell
    for k=1:size(Patches,1)
        patch([Patches(k,1) Patches(k,4) Patches(k,10) Patches(k,7)],[Patches(k,2) Patches(k,5) Patches(k,11) Patches(k,8)],[Patches(k,3) Patches(k,6) Patches(k,12) Patches(k,9)],ones(1,4)*intens(k))
        patch([Patches(k,1) Patches(k,4) Patches(k,10) Patches(k,7)],[Patches(k,2) Patches(k,5) Patches(k,11) Patches(k,8)],[Patches(k,15) Patches(k,18) Patches(k,24) Patches(k,21)],ones(1,4)*intens(k))
        patch([Patches(k,1) Patches(k,4) Patches(k,16) Patches(k,13)],[Patches(k,2) Patches(k,5) Patches(k,17) Patches(k,14)],[Patches(k,3) Patches(k,6) Patches(k,18) Patches(k,15)],ones(1,4)*intens(k))
        patch([Patches(k,4) Patches(k,10) Patches(k,22) Patches(k,16)],[Patches(k,5) Patches(k,11) Patches(k,23) Patches(k,17)],[Patches(k,6) Patches(k,12) Patches(k,24) Patches(k,18)],ones(1,4)*intens(k))
        patch([Patches(k,10) Patches(k,7) Patches(k,19) Patches(k,22)],[Patches(k,11) Patches(k,8) Patches(k,20) Patches(k,23)],[Patches(k,12) Patches(k,9) Patches(k,21) Patches(k,24)],ones(1,4)*intens(k))
        patch([Patches(k,7) Patches(k,1) Patches(k,13) Patches(k,19)],[Patches(k,8) Patches(k,2) Patches(k,14) Patches(k,20)],[Patches(k,9) Patches(k,3) Patches(k,15) Patches(k,21)],ones(1,4)*intens(k))
    end
end
light('Position',[-2,2,20])
lighting phong
material([0.4,0.6,0.5,30])
view([30,45])
set(gca,'PlotBoxAspectRatio',[2.5 2.5 1])
