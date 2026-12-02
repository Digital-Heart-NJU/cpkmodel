function verify_original_network(base)
% 独立MATLAB原生方程验证：仅删除冠脉专属代码，保留非冠脉方程。
if nargin<1, base=fileparts(fileparts(mfilename('fullpath'))); end
pkg=fullfile(base,'package'); src=fullfile(pkg,'third_party','Munneke2023','Source Code','CircAdapt');
ref=fullfile(base,'reference'); cache=fullfile(base,'cache');
addpath(src); addpath(ref,'-begin');
set(0,'DefaultFigureVisible','off');
S=load(fullfile(pkg,'third_party','Munneke2023','PRef.mat')); O=S.P;
J=jsondecode(fileread(fullfile(pkg,'data','original_circulation.json')));
% 修剪原函数的冠脉专属块。没有以空Cor结构旁路原函数。
s=fileread(fullfile(src,'pNodeVDot.m'));
s=strrep(s,'function pNodeVDot','function pNodeVDot_noncor');
a=strfind(s,'% Correction of Coronary ArtVen-flow resistance');
b=strfind(s,'%===== Cavity contributions to node pressure and flow');
assert(numel(a)==1 && numel(b)==1); s=[s(1:a-1),s(b:end)];
s=regexprep(s,'(?m)^iAv2NdCor[^\r\n]*\r?\n','');
s=regexprep(s,'(?m)^DqCav\(:,iAv2NdCor\)[^\r\n]*\r?\n','');
s=regexprep(s,'(?m)^P\.CorArtVen\.VDotMyo[^\r\n]*\r?\n','');
assert(isempty(strfind(s,'CorArtVen')));
f=fopen(fullfile(ref,'pNodeVDot_noncor.m'),'w'); fwrite(f,s); fclose(f);
clear pNodeVDot_noncor;
ci=J.provenance.source_cavity_indices0'+1; ti=J.provenance.source_tube_indices0'+1; vi=J.provenance.source_valve_indices0'+1;
ni=J.provenance.source_node_indices0'+1;
B.General=O.General;
B.General.FacpControl=J.General.FacpControl;
B.ArtVen=O.ArtVen; B.ArtVen.q0AV=J.ArtVen.q0AV';
B.ArtVen.iCavity=J.ArtVen.iCavity'+1; B.ArtVen.iNode=J.ArtVen.iNode'+1;
B.Cavity.n=14; B.Cavity.Name=J.Cavity.Name'; B.Cavity.iNode=1:14;
B.Cavity.Cavity2Node=sparse(1:14,1:14,1,14,16);
B.Node.n=16; B.Node.Name=J.Node.Name'; B.Node.iBaro=3;
B.Tube=O.Tube; B.Tube.Name=J.Tube.Name'; B.Tube.n=8;
fields={'Len','p0','A0','AWall','k','TauL','TauR'};
for j=1:numel(fields), f=fields{j}; B.Tube.(f)=O.Tube.(f)(ti); end
fields={'q','pL','pR','uP','uD'};
for j=1:numel(fields), f=fields{j}; B.Tube.(f)=O.Tube.(f)(:,ti); end
B.Tube.iNodeProx=J.Tube.iNodeProx'+1; B.Tube.iNodeDist=J.Tube.iNodeDist'+1;
B.Tube.Tube2NodeProx=sparse(1:8,B.Tube.iNodeProx,1,8,16);
B.Tube.Tube2NodeDist=sparse(1:8,B.Tube.iNodeDist,1,8,16);
B.Valve=O.Valve; B.Valve.Name=J.Valve.Name'; B.Valve.n=6;
fields={'Len','AOpen','ALeak'};
for j=1:numel(fields), f=fields{j}; B.Valve.(f)=O.Valve.(f)(vi); end
B.Valve.iNodeProx=J.Valve.iNodeProx'+1; B.Valve.iNodeDist=J.Valve.iNodeDist'+1;
B.Valve.Valve2NodeProx=sparse(1:6,B.Valve.iNodeProx,1,6,16);
B.Valve.Valve2NodeDist=sparse(1:6,B.Valve.iNodeDist,1,6,16);
B.Valve.AvValves=[6,5]; B.Valve.AvWalls=[3,5];
B.Wall.T=O.Wall.T(end,:); B.Wall.DADT=O.Wall.DADT(end,:); B.Wall.Am0=O.Wall.Am0(end,:);
global P;
F.description='独立MATLAB原生ArtVenV2p/TubeV2p/ValveqDot/TubeDelays；pNodeVDot只删除冠脉专属段；SI，索引0基。heart_pTrans未含外压，按Thorax覆盖相加。';
F.source_sha256=J.provenance.sha256;
F.cases=cell(1,4);
for ic=1:4
 P=B;
 times=[0,0.127,0.552,0.849]; P.t=times(ic);
 ext=[0,-500,1000,-1200]; ext=ext(ic);
 P.Cavity.V=O.Cavity.V(end,ci); P.Tube.V=O.Tube.V(end,ti); P.Valve.q=O.Valve.q(end,vi);
 if ic==3
   P.Cavity.V=P.Cavity.V.*[1.1,.9,1.08,.92,1.1,.85,1.1,.9,.95,1.05,1,1,1,1];
   P.Tube.V=P.Tube.V.*[1.1,.9,1.2,.8,1.05,.8,.9,.7];
   P.Valve.q=P.Valve.q.*[.8,1.2,1.1,.7,.8,1.1];
 elseif ic==4
   P.Cavity.V(2:2:8)=.15*P.Cavity.V(2:2:8);
   P.Tube.V(5:8)=.1*P.Tube.V(5:8);
 end
 I=struct('FacpControl',P.General.FacpControl,'t',P.t,'external_pressure',ext,'cavity_V',P.Cavity.V,'tube_V',P.Tube.V,'valve_q',P.Valve.q,'heart_pTrans',O.Cavity.pTrans(end,ci(11:14)),'heart_A',O.Cavity.A(end,ci(11:14)),'heart_Z',O.Cavity.Z(end,ci(11:14)));
 P.Cavity.pTrans=zeros(1,14); P.Cavity.A=zeros(1,14); P.Cavity.Z=zeros(1,14);
 P.Cavity.pTrans(11:14)=I.heart_pTrans; P.Cavity.A(11:14)=I.heart_A; P.Cavity.Z(11:14)=I.heart_Z;
 ArtVenV2p; TubeV2p;
 E.artven_pTrans=P.Cavity.pTrans(1:10); E.artven_Z=P.Cavity.Z(1:10); E.artven_A=P.Cavity.A(1:10);
 E.tube=struct;
 fields={'pTrans','ZR','ZL','cR','cL','Att','pSProx','pSDist','A'};
 for j=1:numel(fields), f=fields{j}; E.tube.(f)=P.Tube.(f); end
 % 与网络模型相同的已给定外压：不调用原Bag体积压方程。
 P.Cavity.p=P.Cavity.pTrans; P.Cavity.p(J.Thorax.cavity_indices0+1)=P.Cavity.p(J.Thorax.cavity_indices0+1)+ext;
 P.Tube.p=P.Tube.pTrans; k=J.Thorax.tube_indices0+1;
 P.Tube.p(k)=P.Tube.p(k)+ext; P.Tube.pSProx(k)=P.Tube.pSProx(k)+ext; P.Tube.pSDist(k)=P.Tube.pSDist(k)+ext;
 pNodeVDot_noncor; ValveqDot;
 E.pNode=P.Node.p; E.ANode=P.Node.A; E.YNode=P.Node.Y; E.qNode=P.Node.q;
 E.qAV=P.ArtVen.q; E.qProx=P.Tube.qProx; E.qDist=P.Tube.qDist; E.cavity_VDot=P.Cavity.VDot; E.tube_VDot=P.Tube.VDot; E.valve_qDot=P.Valve.qDot;
 E.total_volume_derivative=sum(P.Cavity.VDot)+sum(P.Tube.VDot);
 TubeDelays;
 rows=mod(round(P.t/P.General.dt)+(0:1),numel(O.t))+1;
 E.delay.rows0=rows-1;
 fields={'q','pL','pR','uP','uD'};
 for j=1:numel(fields), f=fields{j}; E.delay.(f)=P.Tube.(f)(rows,:); end
 E.delay.TauL=P.Tube.TauL; E.delay.TauR=P.Tube.TauR;
 F.cases{ic}=struct('input',I,'expected',E);
end
% 专门核对Fac=1的闭环总血量守恒，包含强静脉塌陷案例。
P.General.FacpControl=1; pNodeVDot_noncor;
F.conservation_fac1=sum(P.Cavity.VDot)+sum(P.Tube.VDot);
assert(abs(F.conservation_fac1)<1e-12);
text=jsonencode(F,'PrettyPrint',true);
f=fopen(fullfile(ref,'original_network_fixture.json'),'w','n','UTF-8'); fwrite(f,text,'char'); fclose(f);
save(fullfile(ref,'original_network_fixture.mat'),'F','-v7');
f=fopen(fullfile(ref,'original_network_validation.txt'),'w','n','UTF-8');
fprintf(f,'独立原生MATLAB网络fixture：4个输入案例；闭环FacpControl=1总血量导数 %.17g m3/s\n',F.conservation_fac1);
fprintf(f,'pNodeVDot_noncor仅剪去冠脉块；其余调用原源码ArtVenV2p TubeV2p ValveqDot TubeDelays。\n'); fclose(f);
disp(['fixture saved: ',fullfile(ref,'original_network_fixture.json')]);
end

