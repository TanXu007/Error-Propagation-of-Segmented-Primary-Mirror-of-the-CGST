%%%%%  This code is used to construct the control matrix for the CGST

f1=80; 
f2=40;
a_h=3e-6; % Edge detection accuracy (nm)
a_da=0.01/206264.806; % tilt detection accuracy (rad)
R=a_h/a_da; % For Edge detection only, R=0

phi=18*pi/180; 
th=phi/2;
b=507.75; 
beta=60*pi/180; 
alp_out=140*pi/180; 
gam_out=(pi/2)-(alp_out/2);
alp_in=122*pi/180; 
gam_in=(pi/2)-(alp_in/2);
a_out=950;  
a_in=838.79; 
aa_out=700; 
aa_in=600; 
h_out=606.22;
h_in=519.62; 
daa_out=1/aa_out;
daa_in=1/aa_in; 
dh_out=1/h_out;
dh_in=1/h_in;
d_out=551.19;
d_in=394.49;
R_out=4000;
R_in=2000;

r11_out= R_out*cos(th-beta)-f1*cos(th-beta)-d_out*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);
r21_out= (R_out-a_out)*cos(th-beta)+f1*cos(th-beta)-d_out*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);
r31_out= R_out*cos(th+beta)-f1*cos(th+beta)-d_out*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);
r41_out= (R_out-a_out)*cos(th+beta)+f1*cos(th+beta)-d_out*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);
r51_out= b*cos(gam_out)*sin(beta)-f2*sin(gam_out+beta)-(d_out-b*cos(gam_out))*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);
r61_out= -b*sin(gam_out)*cos(beta)+f2*sin(gam_out+beta)-(d_out-b*cos(gam_out))*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);
r71_out= -b*sin(gam_out)*cos(beta)+f2*sin(gam_out-beta)-(d_out-b*cos(gam_out))*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);
r81_out= -b*cos(gam_out)*sin(beta)-f2*sin(gam_out-beta)-(d_out-b*cos(gam_out))*cot(th)*cos(beta)+(2/3)*h_out*cos(beta);

r12_out=r31_out; 
r22_out=r41_out;
r32_out=r11_out;
r42_out=r21_out;
r52_out=r81_out;
r62_out=r71_out;
r72_out=r61_out;
r82_out=r51_out;

r13_out= (1/3)*h_out-R_out*cos(th)+d_out*cot(th)+f1*cos(th);
r23_out= (1/3)*h_out-(R_out-a_out)*cos(th)+d_out*cot(th)-f1*cos(th);
r33_out=r13_out;
r43_out=r23_out;
r53_out= (1/3)*h_out+(d_out-b*cos(gam_out))*cot(th)+f2*sin(gam_out);
r63_out= (1/3)*h_out+(d_out-b*cos(gam_out))*cot(th)+(b-f2)*sin(gam_out);
r73_out=r63_out;
r83_out=r53_out;

r11_in= (R_in+a_in)*cos(th-beta)-f1*cos(th-beta)-d_in*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);
r21_in= R_in*cos(th-beta)+f1*cos(th-beta)-d_in*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);
r31_in= (R_in+a_in)*cos(th+beta)-f1*cos(th+beta)-d_in*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);
r41_in= R_in*cos(th+beta)+f1*cos(th+beta)-d_in*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);
r51_in= b*cos(gam_in)*sin(beta)+f2*sin(gam_in-beta)-(d_in-b*cos(gam_in))*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);
r61_in= b*sin(gam_in)*cos(beta)-f2*sin(gam_in-beta)-(d_in-b*cos(gam_in))*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);
r71_in= b*sin(gam_in)*cos(beta)-f2*sin(gam_in+beta)-(d_in-b*cos(gam_in))*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);
r81_in= -b*cos(gam_in)*sin(beta)+f2*sin(gam_in+beta)-(d_in-b*cos(gam_in))*cot(th)*cos(beta)+(2/3)*h_in*cos(beta);

r12_in=r31_in; 
r22_in=r41_in;
r32_in=r11_in;
r42_in=r21_in;
r52_in=r81_in;
r62_in=r71_in;
r72_in=r61_in;
r82_in=r51_in;

r13_in= (1/3)*h_in-(R_in+a_in)*cos(th)+d_in*cot(th)+f1*cos(th);
r23_in= (1/3)*h_in-R_in*cos(th)+d_in*cot(th)-f1*cos(th);
r33_in=r13_in;
r43_in=r23_in;
r53_in= (1/3)*h_in+(d_in-b*cos(gam_in))*cot(th)-f2*sin(gam_in);
r63_in= (1/3)*h_in+(d_in-b*cos(gam_in))*cot(th)-(b-f2)*sin(gam_in);
r73_in=r63_in;
r83_in=r53_in;

%% Control matrix based on edge sensors
% 1、outer ring (Radial edge)
a11=r11_out/h_out; a12=r12_out/h_out; a13=r13_out/h_out; a21=r21_out/h_out; a22=r22_out/h_out; a23=r23_out/h_out;
a32=a11; a31=a12; a33=a13; a42=a21; a41=a22; a43=a23;

A1_out=[a11 a12 a13;
    a21 a22 a23];
B1_out=repmat ({A1_out}, 1, 20);
C1_out=blkdiag (B1_out {:});

A2_out=[-a31 -a32 -a33;
    -a41 -a42 -a43];
B2_out=repmat ({A2_out}, 1, 20);
C2_out=blkdiag (B2_out {:});
C22_out=circshift (C2_out,-3,2);

Ra_out=C1_out+C22_out;

% 2、inner ring (Radial edge)
b11=r11_in/h_in; b12=r12_in/h_in; b13=r13_in/h_in; b21=r21_in/h_in; b22=r22_in/h_in; b23=r23_in/h_in;
b32=b11; b31=b12; b33=b13; b42=b21; b41=b22; b43=b23;

A1_in=[b11 b12 b13;
    b21 b22 b23];
B1_in=repmat ({A1_in}, 1, 20);
C1_in=blkdiag (B1_in {:});

A2_in=[-b31 -b32 -b33;
    -b41 -b42 -b43];
B2_in=repmat ({A2_in}, 1, 20);
C2_in=blkdiag (B2_in {:});
C22_in=circshift (C2_in,-3,2); 

Ra_in=C1_in+C22_in;

% 3、circumferential edge
a51=r51_out/h_out; a52=r52_out/h_out; a53=r53_out/h_out; a61=r61_out/h_out; a62=r62_out/h_out; a63=r63_out/h_out;
b51=r51_in/h_in; b52=r52_in/h_in; b53=r53_in/h_in; b61=r61_in/h_in; b62=r62_in/h_in; b63=r63_in/h_in;

a81=a52; a82=a51; a83=a53; a71=a62; a72=a61; a73=a63;
b82=b51; b81=b52; b83=b53; b72=b61; b71=b62; b73=b63;

A1_c=[a51 a52 a53;
      a61 a62 a63;
      a71 a72 a73;
      a81 a82 a83];
B1_c=repmat ({A1_c}, 1, 20);
C1_c=blkdiag (B1_c {:});

A2_c=[-b51 -b52 -b53;
      -b61 -b62 -b63;
      -b71 -b72 -b73;
      -b81 -b82 -b83;];  
B2_c=repmat ({A2_c}, 1, 20);
C2_c=blkdiag (B2_c {:});
C22_c=circshift (C2_c,2,1);

Cir=[C1_c C22_c];

% 4
contr_A=blkdiag(Ra_out,Ra_in); % 内外环径向矩阵拼接
Contr_edge=[contr_A; Cir];   

%% Control matrix based on tilt sensors
% 1、Tip (Ry)
T0_out=[daa_out, -daa_out, 0];
T0_in=[daa_in, -daa_in, 0]; 
T_out=repmat ({T0_out}, 1, 20);
TT_out=blkdiag (T_out {:});
T_in=repmat ({T0_in}, 1, 20);
TT_in=blkdiag (T_in {:});
Tip=blkdiag(TT_out,TT_in);

% 2、Tilt (Rx)
C1_out=dh_out/2; C2_out=C1_out; C3_out=(-1)*dh_out; 
C1_in=dh_in/2; C2_in=C1_in; C3_in=(-1)*dh_in; 

TL0_out=[C1_out, C2_out, C3_out];
TL0_in=[C1_in, C2_in, C3_in]; 
TL_out=repmat ({TL0_out}, 1, 20);
TTL_out=blkdiag (TL_out {:});
TL_in=repmat ({TL0_in}, 1, 20);
TTL_in=blkdiag (TL_in {:});
Tilt=blkdiag(TTL_out,TTL_in);

Contr_T =R.*[Tip;Tilt];  

%% error multiplier
ContrMatrix=[Contr_edge;Contr_T];
[U,W,V]=svd(ContrMatrix);
Singular_value=diag(W);

nn=116; % Number of detectable modes
Multiplier_SingleMode=((Singular_value(1:nn).^(-2))./120).^(1/2);
Multiplier_Global=(sum((Singular_value(1:nn).^(-2))./120))^(1/2); 