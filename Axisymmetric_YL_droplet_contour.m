clear
clc
close all
STension = 74*10^-3;        % Assume water
% Height = [4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20];               % Liquid column height in mm
% Diameter = [2 2.3 2.5 3 3.5 4 4.5];              % Liquid column / well diameter in mm
Diameter = [4.5 4 3.5 3 2.5 2.3 2 1.8 1.5 1];              % Liquid column / well diameter in mm

BottomRadius = Diameter.*10^-3/2;     
Volume = zeros(2,size(Diameter,2));
TotalPressure = 136; % [3mm = 211.64, 5mm = 136, 8mm = 86.96]
TargetAngle = 175;  % Assumption of contact angle at the superomniphobic surface
BottomAngle = 150;
TargetRadians = TargetAngle*pi/180;
BottomRadians = BottomAngle*pi/180;
AngleStep = 2;Error = 0.001;
HeightG = 0.6*10^-3;         % 0.4mm gap height
Partition = 500;
tspan = linspace(0,HeightG,Partition);
%         HeightC = Height(h);
%         DiameterC = Diameter(d);
%         PressureH = 9.8*HeightC;
%         PressureL = 2*STension/(DiameterC*10^-3/2);
TopAngle = 80;
BottomAngle = 150;
AngleStep = 5;Error = 0.001;
for d = 1:size(Diameter,2)
        TopAngle = 80;
        BottomAngle = 150;
        AngleStep = 5;Error = 0.001;
    while abs(TopAngle - TargetAngle) > Error*TargetAngle
        BottomRadians = BottomAngle*pi/180;
        FirstDerivative = -cot(BottomRadians);
        syms y(t)
        [V] = odeToVectorField(diff(y,2)==(-TotalPressure/STension+1/(y*sqrt(1+(diff(y))^2)))*(1+(diff(y)^2))^(3/2));
        M = matlabFunction(V,'vars',{'t','Y'});
        [t,y] = ode45(M,tspan,[BottomRadius(d) FirstDerivative]);
        plot(y(:,1),t,'-'); axis equal;
        hold on
        pause(0.1)
        TopAngle = 180/pi*acot((y(end,1)-y(end-1,1))/(t(end)-t(end-1)));
        if TopAngle < 0
            TopAngle = TopAngle + 180;
        end
        TopAngle;
        if abs(TopAngle - TargetAngle) <= Error*TargetAngle
            break
        end
        if TopAngle < TargetAngle
            BottomAngle = BottomAngle - AngleStep;
        end
        if TopAngle > TargetAngle
            BottomAngle = BottomAngle + AngleStep;
            AngleStep = AngleStep/2;
        end
    end
    HeightSlice = HeightG/499;
    Vol = 0;
    for k = 2:500
        SliceVol = pi*HeightSlice/3*(y(k-1,1)^2+y(k-1,1)*y(k,1)+y(k,1)^2);
        Vol = Vol + SliceVol;
    end
    Volume(1,d)=Vol
    Volume(2,d)=y(end,1)
    close all
end
Diameter
TopDiameter = Volume(2,:).*1000*2