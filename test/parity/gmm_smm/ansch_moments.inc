// The matched_moments block of the same file, unchanged: many of its lines are the same moment
matched_moments;
%first-order product moments
YGR;
YGR(-1);   %redundant
YGR(0)^1;  %redundant
YGR^1;     %redundant
YGR^1*INFL^0*INT^0; %redundant
INFL(+2)^1;
INT(-2);
INT(2);    %redundant
%second-order contemporenous product moments
YGR^2;
YGR(-1)^2; %redundant
YGR*YGR;   %redundant
YGR(1)*YGR(1);  %redundant
INFL*YGR;
YGR*INFL;  %redundant
YGR(2)*INT(2);
INT(2)*YGR(2); %redundant
INT(2)^1*YGR(2)^1; %redundant
YGR(2)^1*INT(2)^1; %redundant
INFL(-2)^1*INFL(-2)^1;
INFL(-1)*INT(-1);
INT(0)^1*INT^1;
INT(0)^1*INT^1*YGR(2)^0*INT(-2)^0*INFL^0; %redundant
%second-order temporal product moments
YGR*YGR(-1);
YGR(3)*YGR(2); %redundant
YGR(2)*YGR(3); %redundant
YGR(-2)*YGR(-1); %redundant
INT(3)^1*INT(-2)^1;
YGR(5)^0*INFL*INFL(2)^1;
YGR(5)^1*INFL(-3)^1;
INFL(-3)^1*YGR(5)^1; %redundant
INFL(3)*INT(2);
end;
