[r,v]=COE2RV(8000,0.000135,0,0,51.64,0);
X0=[r';v'];
dt=1;
% times=0:dt:15000;
% 
% options = odeset('reltol', 1.e-8, ...
%     'abstol', 1.e-8);
% 
% [~, State1] = ode45(@(t,y) dEOM(t,y),times, X0,options);
State1 = State;
xv=State1(:,1);
RECI=State1(:,1:3)';
t0=juliandate(2025,1,1,11,59,28);
t0=t0:dt/86400:(dt/86400)*(length(xv)-1)+t0;
ra=zeros(length(xv),1);
dec=zeros(length(xv),1);
for i=1:length(xv)
    
theta=gmst(t0(i)-2400000.5);
Q = [ cos(theta) sin(theta) 0
-sin(theta) cos(theta) 0
0 0 1];
RECEF=Q*State1(i,1:3)';
[ra(i), dec(i)] = ra_and_dec_from_r(RECEF);
end

o=imread('EARTH.jpg');
xlim([-180 180]);
ylim([-90 90]);
hold on
image([-180 180],[90 -90],o)

xlabel('longitude (degrees)');
ylabel('Latitude (degrees)');
axis equal
grid on
for i = 1:11
    plot([-180+i*30,-180+i*30],[-90,90],'Color','#C0C0C0',...
        'LineWidth',0.5,'LineStyle','-');
end
for i = 1:5
    plot([-180,180],[-90+i*30,-90+i*30],'color','#C0C0C0',...
        'LineWidth',0.5,'LineStyle','-');
end


plot(ra,dec,'.r')
axis ([-180 180 -90 90]);
xticks(-180:30:180);
yticks(-90:30:90);
text(-160, -65,['epoch :',string(datetime(t0(end),'convertfrom','juliandate'))],'Color','red','FontSize',12,'fontweight','bold');
text(ra(1),dec(1),'START','FontSize',15,'Color','w');
text(ra(end),dec(end),'END','FontSize',15,'Color','w')
function gmst2ime = gmst(Mjd_UT1)
Secs = 86400;                       % Seconds per day
MJD_J2000 = 51544.5;
Mjd_0 = floor(Mjd_UT1);
UT1   = Secs*(Mjd_UT1-Mjd_0);       % [s]
T_0   = (Mjd_0  -MJD_J2000)/36525;
T     = (Mjd_UT1-MJD_J2000)/36525;
gmst2  = 24110.54841 + 8640184.812866.*T_0 + 1.002737909350795.*UT1...
    + (0.093104-6.2e-6.*T).*T.*T;  % [s]
gmst2ime = 2*pi*Frac2(gmst2/Secs);
end
 function [ra, dec] = ra_and_dec_from_r(r)
            % ––––––––––––––––––––––––––––––––––––––––––––––
            dec = atan2(r(3),sqrt(r(1)^2+r(2)^2))*180/pi;
            ra=atan2(r(2),r(1))*180/pi;
 end

 function [dydt]=dEOM(~,y)

rv=y(1:3);
R1=norm(rv);
mue=398600.44189;
rdot=y(4:6);
rddot = -mue*rv/R1^3;
dydt = [rdot;rddot];
end

