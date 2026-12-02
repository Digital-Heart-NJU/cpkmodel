function export_arts2024_reference
% 离线原始源码对照；不得作为生产求解器运行。
root=fileparts(fileparts(mfilename('fullpath')));
src=fullfile(root,'package','third_party','Arts2024ContractionModel','CircAdaptXC07');
addpath(src); cd(fullfile(root,'runtime')); global P; PNew; base=P; pnew_original=P;
par.schema_version=1;
par.source.commit='d8bebc1c9dc99031abe5412e09f1af9322aa276c';
par.source.description='Arts2024 PNew原始默认值；MATLAB仅离线导出；运行时Python内置数值实现。';
par.order.patch={'La','Ra','Lv','Sv','Rv'}; par.order.chamber={'Ra','La','Lv','Rv'};
par.order.valve={'VcRa','PuVeLa','LvAo','RvPuAr','RaRv','LaLv'};
par.order.port={'TV','PV','SA','PA'};
par.general=struct('q0',P.General.q0,'p0',P.General.p0,'period_s',P.General.tCycle,'reference_period_s',P.General.tCycleRef,'rho_b',P.General.RhoB);
fields={'ApRef','VWall','SfP','kP','SfA','hAct','hMyo','hBare','hRef','gTit','LnbC','fD','hSe','vMx','TauCa','CaS','CaD','YCaS','YCaD','aTauCa','avMx','aCaS','aCaD','aYCaS','aYCaD','FacYCa','TauRefrac'};
for j=1:numel(fields), par.patch.(fields{j})=P.Patch.(fields{j}); end
par.wall.ApDead=P.Wall.ApDead; ix=[1,4,6,3,2,5];
for f={'AOpen','ALeak','Len'}, par.valve.(f{1})=P.Valve.(f{1})(ix); end
par.bag=struct('k',P.Bag.k(1),'pAdapt',P.Bag.pAdapt(1),'VRef',P.Bag.VRef(1));
par.initial.chamber_volume_m3=[P.Chamber.V(2),P.Chamber.V(1),P.TriSeg.VL,P.TriSeg.VR];
par.initial.triseg_volume_m3=P.TriSeg.V; par.initial.junction_radius_m=P.TriSeg.Y;
par.initial.Xb=P.Patch.Xb; par.initial.Lsi=P.Patch.Lsi; par.initial.flow_m3_s=P.Valve.q(ix);
par.timings.PNew_tDep=P.Patch.tDep; par.timings.tEnd=P.Patch.tEnd;
par.timings.PNew_path_delay_s=P.DepPath.Delay;
P.t=base.t; TimingInit; par.timings.normal_tDep=P.Patch.tDep;
par.timings.normal_path_delay_s=P.DepPath.Delay; par.timings.tDep=P.Patch.tDep; par.timings.definition='PNew后再执行一次TimingInit（首次积分前），AV=.13s的固定正常表'; base.Patch.tDep=P.Patch.tDep; base.DepPath.Delay=P.DepPath.Delay; P=base;
par.port_area_m2=[Get('Tube','A0','VcBrVe'),P.ArtVen.A0(2,5),Get('Tube','A0','AoBrAr'),P.ArtVen.A0(1,5)];
par.source.port_area_explanation='TV=Tube VcBrVe.A0（Vc侧）；PV=ArtVen Pu.A0静脉侧；SA=Tube AoBrAr.A0；PA=ArtVen Pu.A0动脉侧，均为PNew原始默认横截面。';
writejson(fullfile(root,'package','data','arts2024_parameters.json'),par);
ref.schema_version=1; ref.source=par.source; ref.patch_order=par.order.patch; ref.chamber_order=par.order.chamber; ref.valve_order=par.order.valve;
ref.description='只调用原始组件函数取得固定输入下的代数与导数参考，未运行完整MATLAB循环，也未用MATLAB推进新模型。';
ref.parameters=par; ref.component_chamber_order={'La','Ra'}; ref.node_index_convention='MATLAB 1-based; node arrays preserve upstream nodes; valve index/q/qDot arrays are all reordered to ref.valve_order'; ref.source_valve_order={'VcRa','RaRv','RvPuAr','PuVeLa','LaLv','LvAo'};
vols=[par.initial.chamber_volume_m3;[55,45,125,135]*1e-6;[40,35,50,65]*1e-6;[0.3,0.4,2,3]*1e-6];
times=[0,0.08,0.2,0.55];
xb=[par.initial.Xb;[0.8,1.2,5,6,4];[3,2.5,14,12,11];[0.3,0.5,2,3,2.5]];
lsi=[par.initial.Lsi;[2.05,2.12,2.08,2.09,2.15];[1.95,1.92,1.9,1.94,1.98];[2.05,2.02,2.0,2.01,2.02]];
checkpoint=fullfile(root,'reference','checkpoint_chamber_volumes.json');
if exist(checkpoint,'file'), cv=jsondecode(fileread(checkpoint)); vols(end+1,:)=cv.chamber_volume_m3; times(end+1)=0.18; xb(end+1,:)=[1,1,8,7,6]; lsi(end+1,:)=[2.05,2.1,2.0,2.02,2.08]; end
cases=cell(1,numel(times));
for k=1:numel(times)
 P=base; P.General.dt=50e-6; P.t=times(k); P.Chamber.V=vols(k,[2,1]); P.TriSeg.VL=vols(k,3); P.TriSeg.VR=vols(k,4);
 P.Patch.Xb=xb(k,:); P.Patch.Lsi=lsi(k,:);
 c.name=sprintf('component_case_%d',k); c.input.t_s=P.t; c.input.dt_s=P.General.dt;
 c.input.chamber_volume_m3=vols(k,:); c.input.Xb=P.Patch.Xb; c.input.Lsi=P.Patch.Lsi;
 c.input.triseg_volume_m3=P.TriSeg.V; c.input.junction_radius_m=P.TriSeg.Y; c.input.tDep=P.Patch.tDep;
 WallLinearA2T;
 c.sarcsf=select(P.Patch,{'Ef','Sf','DSfDEf','SfEcm'});
 c.linear_wall=select(P.Wall,{'Aw0','DADT','VWall'});
 c.linear_patch=select(P.Patch,{'DADT','Ap0'});
 ChamberV2p; TriSegV2p;
 c.wall=select(P.Wall,{'Aw0','DADT','T','Aw','Cm','pTrans'});
 c.chamber=select(P.Chamber,{'A','Z','pTrans'});
 c.triseg=select(P.TriSeg,{'VDot','YDot','VS','YS','AL','AR','ZL','ZR','pTransL','pTransR'});
 Wall2SarcDot;
 c.sarc=select(P.Patch,{'LsiDot','XbDot','Ca','Ls','Sf','Ef','Ap','T'});
 pBag; c.bag=select(P.Bag,{'V','pTrans','p'});
 q=[20,-10,35,25,-5,15]*1e-6; if k==1, q=zeros(1,6); end
 P.Valve.q=q; P.Node.p=(1:P.Node.n)*100; P.Node.A=ones(1,P.Node.n)*0.004;
 % 严格给定节点p/A，包含正反向流；不使用pNodeVDot网络闭合。
 for jj=1:6, P.Node.p(P.Valve.iNodeProx(jj))=800+230*jj; end
 c.valve.input_node_p_pa=P.Node.p; c.valve.input_node_area_m2=P.Node.A;
 c.valve.input_node_prox=P.Valve.iNodeProx(ix); c.valve.input_node_dist=P.Valve.iNodeDist(ix);
 c.valve.input_q_m3_s=P.Valve.q(ix); ValveqDot; c.valve.qDot_m3_s2=P.Valve.qDot(ix);
 cases{k}=c;
end
ref.cases=[cases{:}];
writejson(fullfile(root,'package','tests','fixtures','arts2024_reference.json'),ref);
save(fullfile(root,'reference','arts2024_PNew_original.mat'),'pnew_original'); save(fullfile(root,'reference','arts2024_reference_input_normal.mat'),'base');
fprintf('EXPORT_OK cases=%d MATLAB=%s\n',numel(cases),version);
fprintf('patch=%s\n',strjoin(base.Patch.Name,','));
fprintf('PNew tDep=\n'); disp(par.timings.PNew_tDep); fprintf('normal tDep=\n'); disp(par.timings.normal_tDep);
fprintf('port_area_m2='); disp(par.port_area_m2);
end
function s=select(x,fields)
s=struct; for j=1:numel(fields), s.(fields{j})=x.(fields{j}); end
end
function writejson(path,s)
parent=fileparts(path); if ~exist(parent,'dir'), mkdir(parent); end
fid=fopen(path,'w','n','UTF-8'); assert(fid>=0); fprintf(fid,'%s\n',jsonencode(s,'PrettyPrint',true)); fclose(fid);
end



