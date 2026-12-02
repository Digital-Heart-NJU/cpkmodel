function export_trajectory(steps)
if nargin==0,steps=[.0005 .00025 .000125];end
% 原P2SVar/SVar2P/P2SVarDot/OdeCA；心脏函数为固定来源未经修改函数。
here=fileparts(mfilename('fullpath'));package=fileparts(fileparts(here));
addpath(here);addpath(fullfile(package,'third_party','Munneke2023','Source Code','CircAdapt'));
global ORIGINAL_Q ORIGINAL_INPUT ORIGINAL_VID ORIGINAL_PORT_A P
raw=load(fullfile(package,'third_party','Munneke2023','PRef.mat'),'P');
ORIGINAL_Q=raw.P;ORIGINAL_INPUT=load(fullfile(here,'trajectory_input.mat'));
vnames={'VcRa','PuVeLa','LvAo','RvPuAr','RaRv','LaLv'};
ORIGINAL_VID=cellfun(@(s)find(strcmp(ORIGINAL_Q.Valve.Name,s)),vnames);
Q=ORIGINAL_Q;
ORIGINAL_PORT_A=[Q.Tube.A(end,strcmp(Q.Tube.Name,'VcBrVe')),Q.Cavity.A(end,strcmp(Q.Cavity.Name,'PuVe')),...
    Q.Tube.A(end,strcmp(Q.Tube.Name,'AoBrAr')),Q.Cavity.A(end,strcmp(Q.Cavity.Name,'PuAr'))];
for dt=steps
    x=ORIGINAL_INPUT.initial_heart(:)';
    P=struct('General',Q.General,'t',0);
    P.Cavity=struct('n',4,'V',x(1:4));P.Tube=struct('n',0,'V',zeros(1,0));
    P.CorArtVen=struct('n',0,'VMyo',zeros(1,0));
    P.Valve=struct('n',6,'q',x(47:52));P.Patch=struct('n',20,'C',x(7:26),'Lsi',x(27:46));
    P.TriSeg=struct('n',1,'V',x(5),'Y',x(6));
    P2SVar;
    ORIGINAL_INPUT.dt_s=dt;
    encoded=OdeCA('original_trajectory_rhs',dt,.85,P.SVar);
    n=size(encoded,1);states=zeros(n,52);pressure=zeros(n,4);node_pressure=zeros(n,8);
    for j=1:n
        P.SVar=encoded(j,:);P.General=Q.General;
        P.Cavity.n=4;P.Tube.n=0;P.CorArtVen.n=0;P.Valve.n=6;P.Patch.n=20;P.TriSeg.n=1;
        SVar2P;
        states(j,:)=[P.Cavity.V,P.TriSeg.V,P.TriSeg.Y,P.Patch.C,P.Patch.Lsi,P.Valve.q];
        c=original_trajectory_case(encoded(j,1),states(j,:),dt);
        e=original_heart_point(Q,c,ORIGINAL_VID,ORIGINAL_PORT_A);
        pressure(j,:)=e.pressure_mmhg;node_pressure(j,:)=e.node_pressure_mmhg;
    end
    time=encoded(:,1);
    save(fullfile(here,sprintf('original_trajectory_%dus.mat',round(dt*1e6))),...
        'time','states','pressure','node_pressure','encoded','dt','-v7');
    fprintf('独立原式整搏：dt=%g, %d点，全部有限=%d\n',dt,n,all(isfinite(states),'all'));
end
end
