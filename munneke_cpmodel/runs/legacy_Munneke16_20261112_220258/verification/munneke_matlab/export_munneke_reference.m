function export_munneke_reference
% 只用于离线验证；直接调用未经修改的 Munneke2023 原始 MATLAB 函数。
here=fileparts(mfilename('fullpath'));
package=fileparts(fileparts(here));
source=fullfile(package,'third_party','Munneke2023','Source Code','CircAdapt');
addpath(source); set(groot,'defaultFigureVisible','off');
ref=fullfile(package,'third_party','Munneke2023','PRef.mat');
raw=load(ref,'P'); Q=raw.P;
names={'Ra','La','Lv','Rv'};
cid=cellfun(@(s)find(strcmp(Q.Cavity.Name,s)),names);
vnames={'VcRa','PuVeLa','LvAo','RvPuAr','RaRv','LaLv'};
vid=cellfun(@(s)find(strcmp(Q.Valve.Name,s)),vnames);
q=Q.Valve.q(end,vid);
q(1)=q(1)+Q.Valve.q(end,strcmp(Q.Valve.Name,'CsRa'));
x0=[Q.Cavity.V(end,cid),Q.TriSeg.V(end),Q.TriSeg.Y(end),...
    Q.Patch.C(end,:),Q.Patch.Lsi(end,:),q];
ports=[Q.Tube.A(end,strcmp(Q.Tube.Name,'VcBrVe')),...
    Q.Cavity.A(end,strcmp(Q.Cavity.Name,'PuVe')),...
    Q.Tube.A(end,strcmp(Q.Tube.Name,'AoBrAr')),...
    Q.Cavity.A(end,strcmp(Q.Cavity.Name,'PuAr'))];
cases=cell(1,6);
cases{1}=makecase('PRef末态正常',0.85,50e-6,x0,[6 9 90 15],-2);
x=x0; x(1:4)=x(1:4).*[1.15 .9 1.12 .88];
cases{2}=makecase('腔容积扰动',0.6,50e-6,x,[6 9 90 15],-2);
x=x0; x(7:26)=[.45 .6 .8*ones(1,12) .65*ones(1,5) .5];
x(27:46)=x(27:46).*[1.01 .99 linspace(.98,1.02,12) ones(1,5) 1.015];
cases{3}=makecase('心肌激活与逐Patch长度扰动',0.3,50e-6,x,[6 9 90 15],-2);
x=x0; x(47:52)=[-8 -12 -10 -8 -5 -7]*1e-6;
cases{4}=makecase('逆流及瓣口关闭',0.1,50e-6,x,[2 3 120 30],-2);
cases{5}=makecase('胸膜及四端口压力扰动',0.1,50e-6,x0,[12 16 105 22],4);
x=x0; x(1:4)=x(1:4).*[.93 1.1 1.05 1.1]; x(7:26)=x(7:26)+.02;
cases{6}=makecase('25微秒步长',0.6,25e-6,x,[8 12 85 18],-5);
for k=1:numel(cases)
    cases{k}.expected=evaluate_original(Q,cases{k},vid,ports);
    assert(all(isfinite(cases{k}.expected.derivative)),'非有限参考导数');
    fprintf('参考案例 %d：%s；导数52项；瓣开放=%s\n',k,cases{k}.name,mat2str(cases{k}.expected.valve_open_fraction));
end
out=struct('source_commit','85d9d8bdaddb6b09902ba3578cba1721caa6e145',...
    'reference_git_blob_sha1','ea17f2316eccde1fd2d62089ed4751fcfc3c274c',...
    'reference_sha256','d195f2012590bd2101e6d91b5fd8f8283c50e94b4a2bd5fb2318081d511214d9',...
    'generator','MATLAB R2025b + 原始 Munneke2023 MATLAB函数；未调用Python移植',...
    'state_order',{{'V_Ra','V_La','V_Lv','V_Rv','TriSegV','TriSegY','C20','Lsi20','q6'}},...
    'cavity_order',{names},'wall_order',{{'La','Ra','Lv','Sv','Rv'}},...
    'node_order',{{'Ra','La','Lv','Rv','TV','PV','SA','PA'}},...
    'valve_order',{vnames},'port_order',{{'TV','PV','SA','PA'}},...
    'port_area_m2',ports,'pressure_conversion_pa_per_mmhg',133.322368,...
    'notes','四次原SVarDot材料几何循环；四腔和五壁心包；四理想压力端口；无冠脉、供需调节、PFC；节点消元为独立适配',...
    'cases',{[cases{:}]});
fixture=fullfile(package,'tests','fixtures','munneke_reference.json');
if ~isfolder(fileparts(fixture)), mkdir(fileparts(fixture)); end
fid=fopen(fixture,'w','n','UTF-8'); assert(fid>=0); fprintf(fid,'%s\n',jsonencode(out,PrettyPrint=true)); fclose(fid);
save(fullfile(here,'munneke_reference_original.mat'),'out','-v7');
fprintf('真实MATLAB参考已输出：%s\n',fixture);
end

function c=makecase(name,t,dt,x,ports,ppl)
c=struct('name',name,'t_s',t,'dt_s',dt,'state',x,...
    'port_pressure_mmhg',ports,'pleural_mmhg',ppl);
end

function e=evaluate_original(Q,c,vid,portArea)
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
