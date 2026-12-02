function e=original_heart_point(Q,c,vid,portArea)
global P
P=struct(); P.General=Q.General; P.General.dt=c.dt_s; P.t=c.t_s;
P.Patch=Q.Patch;
fn=fieldnames(P.Patch);
for k=1:numel(fn)
    a=P.Patch.(fn{k});
    if isnumeric(a)&&size(a,1)==numel(Q.t)
        P.Patch.(fn{k})=a(end,:);
    end
end
x=c.state;
P.Patch.C=x(7:26); P.Patch.Lsi=x(27:46);
P.Wall=struct('n',5,'iPatch',double(Q.Wall.iPatch),'nPatch',double(Q.Wall.nPatch),...
    'AmDead',Q.Wall.AmDead,'VWall',zeros(1,5),'Am0',zeros(1,5),'DADT',zeros(1,5),...
    'T',zeros(1,5),'Am',zeros(1,5),'Cm',zeros(1,5),'pTrans',zeros(1,5));
P.Cavity=struct('n',4,'V',x(1:4),'A',zeros(1,4),'Z',zeros(1,4),'pTrans',zeros(1,4));
P.Chamber=struct('n',2,'iCavity',[2 1],'iWall',[1 2]);
P.TriSeg=struct('n',1,'iCavity',3,'iWall',3,'V',x(5),'Y',x(6));
PatchWallA2T;
e.initial_linear_patch=struct('Am0',P.Patch.Am0,'DADT',P.Patch.DADT,...
    'Ef',P.Patch.Ef,'Sf',P.Patch.Sf,'DSfDEf',P.Patch.DSfDEf,...
    'CDot',P.Patch.CDot,'LsiDot',P.Patch.LsiDot,'Ls',P.Patch.Ls,...
    'SfEcm',P.Patch.SfEcm,'SfTit',P.Patch.SfTit);
e.initial_linear_wall=struct('Am0',P.Wall.Am0,'DADT',P.Wall.DADT,'VWall',P.Wall.VWall);
% 以下四次循环逐行保留原始 SVarDot 的求值顺序。
for iter=1:4
    ChamberV2p;
    TriSegV2p;
    Wall2Patch2Sarc;
    Am=P.Patch.Am0+P.Patch.T.*P.Patch.DADT;
    Ef=0.5*log(P.Patch.Am./P.Patch.AmRef);
    P.Patch.Am=Am; P.Patch.Ef=Ef;
    SarcEf2Sf;
    Sf=P.Patch.Sf; DSfDEf=P.Patch.DSfDEf;
    DEf=Sf./DSfDEf;
    DADT=4.*Am.^2./bsxfun(@times,DSfDEf,P.Patch.VWall);
    Am0=Am.*exp(-2*DEf);
    P.Patch.DADT=DADT; P.Patch.Am0=Am0;
    for iWall=1:P.Wall.n
        iPatch=(P.Wall.iPatch(iWall)-1)+(1:P.Wall.nPatch(iWall));
        P.Wall.VWall(iWall)=sum(P.Patch.VWall(iPatch));
        P.Wall.Am0(:,iWall)=P.Wall.AmDead(iWall)+sum(P.Patch.Am0(:,iPatch),2);
        P.Wall.DADT(:,iWall)=sum(P.Patch.DADT(:,iPatch),2);
    end
end
% 适配边界：冠脉/血管不参与心包，四端口为理想压力源。
ib=find(strcmp(Q.Bag.Name,'Peri'));
bagVolume=sum(P.Cavity.V)+sum(P.Wall.VWall);
peri=Q.Bag.pAdapt(ib)*(bagVolume/Q.Bag.VRef(ib))^Q.Bag.k(ib);
mm=133.322368; % 沿用桌面外围16池现有settings.PA接口常量；原函数内部全SI。
P.Cavity.p=P.Cavity.pTrans+peri+c.pleural_mmhg*mm;
% 节点顺序 Ra La Lv Rv TV PV SA PA；incidence(i,j)为瓣j流入节点i。
prox=[5 6 3 4 1 2]; dist=[1 2 7 8 4 3];
inc=zeros(8,6);
for k=1:6, inc(prox(k),k)=-1; inc(dist(k),k)=1; end
net=inc*x(47:52)';
P.Node.p=[P.Cavity.p+P.Cavity.Z.*net(1:4)',c.port_pressure_mmhg*mm];
P.Node.A=[P.Cavity.A,portArea]+max(Q.Valve.AOpen(vid),Q.Valve.ALeak(vid))*abs(inc)';
P.Valve=struct('n',6,'iNodeProx',prox,'iNodeDist',dist,'q',x(47:52),...
    'AOpen',Q.Valve.AOpen(vid),'ALeak',Q.Valve.ALeak(vid),'Len',Q.Valve.Len(vid),...
    'AvWalls',[5 3],'AvValves',[5 6]);
ValveqDot;
e.derivative=[net(1:4)',P.TriSeg.VDot,P.TriSeg.YDot,P.Patch.CDot,P.Patch.LsiDot,P.Valve.qDot];
e.pressure_mmhg=P.Cavity.p/mm; e.source_pressure_mmhg=e.pressure_mmhg;
e.node_pressure_mmhg=P.Node.p/mm;
e.volume_ml=x(1:4)*1e6; e.flow_ml_s=x(47:52)*1e6;
e.C=P.Patch.C; e.Lsi=P.Patch.Lsi; e.sarcomere_length=P.Patch.Ls;
e.patch_stress_pa=P.Patch.Sf; e.patch_stiffness_pa=P.Patch.DSfDEf;
e.patch_ecm_stress_pa=P.Patch.SfEcm; e.patch_titin_stress_pa=P.Patch.SfTit;
e.patch_strain=P.Patch.Ef; e.patch_area_m2=P.Patch.Am;
e.wall_tension_N_m=P.Wall.T; e.wall_area_m2=P.Wall.Am;
e.wall_curvature_m_inv=P.Wall.Cm; e.wall_Am0_m2=P.Wall.Am0;
e.wall_compliance_m3_N=P.Wall.DADT;
e.patch_Am0_m2=P.Patch.Am0; e.patch_compliance_m3_N=P.Patch.DADT;
e.cavity_area_m2=P.Cavity.A; e.source_impedance_pa_s_m3=P.Cavity.Z;
e.cavity_transmural_pressure_pa=P.Cavity.pTrans; e.node_area_m2=P.Node.A;
e.pericardial_pressure_mmhg=peri/mm; e.pericardial_volume_m3=bagVolume;
e.valve_open_fraction=P.Valve.A; e.valve_acceleration_m3_s2=P.Valve.qDot;
e.activation_delay_s=P.Patch.Depolarization(1,:);
e.triseg_volume_m3=P.TriSeg.VS; e.junction_radius_m=P.TriSeg.YS;
end
