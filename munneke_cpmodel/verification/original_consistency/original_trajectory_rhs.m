function out=original_trajectory_rhs(s)
global P ORIGINAL_Q ORIGINAL_INPUT ORIGINAL_VID ORIGINAL_PORT_A
P.SVar=s';P.General=ORIGINAL_Q.General;
P.Cavity.n=4;P.Tube.n=0;P.CorArtVen.n=0;P.Valve.n=6;P.Patch.n=20;P.TriSeg.n=1;
SVar2P;
t=P.t;x=[P.Cavity.V,P.TriSeg.V,P.TriSeg.Y,P.Patch.C,P.Patch.Lsi,P.Valve.q];
e=original_heart_point(ORIGINAL_Q,original_trajectory_case(t,x,ORIGINAL_INPUT.dt_s),ORIGINAL_VID,ORIGINAL_PORT_A);
P.General=ORIGINAL_Q.General;P.tDot=1;
P.Cavity.V=x(1:4);P.Cavity.VDot=e.derivative(1:4);
P.CorArtVen.VMyo=zeros(1,0);P.CorArtVen.VDotMyo=zeros(1,0);
P.Tube.V=zeros(1,0);P.Tube.VDot=zeros(1,0);
P.Valve.q=x(47:52);P.Valve.qDot=e.derivative(47:52);
P.Patch.CDot=e.derivative(7:26);P.Patch.LsiDot=e.derivative(27:46);
P.TriSeg.V=x(5);P.TriSeg.Y=x(6);P.TriSeg.VDot=e.derivative(5);P.TriSeg.YDot=e.derivative(6);
P2SVarDot;out=P.SVarDot';
end
