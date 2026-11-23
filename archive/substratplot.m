% substratplot.m

ifig = 1;
fa = .05;
% xy68 = csvread('xy68.csv',1,1);
% xy705 = csvread('xy705.csv',1,1);
% xy735 = csvread('xy735.csv',1,1);
% xy76 = csvread('xy76.csv',1,1);
% ltr = csvread('ltr.csv',1,1);
% btr = csvread('btr.csv',1,1);

xy68 = csvread('lonlat68.csv',1,1);
xy705 = csvread('lonlat705.csv',1,1);
xy735 = csvread('lonlat735.csv',1,1);
xy76 = csvread('lonlat76.csv',1,1);
ltr = csvread('ltr.csv',1,1);
btr = csvread('btr.csv',1,1);
j0 = csvread('j0.csv',1,1);
j1 = csvread('j1.csv',1,1);
j2 = csvread('j2.csv',1,1);
j3 = csvread('j3.csv',1,1);
j4 = csvread('j4.csv',1,1);

j68 = 2:(length(unique(xy68(:,3))));
j705 = 2:(length(unique(xy705(:,3))));
j735 = 2:(length(unique(xy735(:,3))));
j76 = 2:(length(unique(xy76(:,3))));
col = repmat('rgbmyc',[1 4]);

figure(ifig);
if jclf > 0
    clf;
end
hold on;

lb = xy68;
js = j68;
for j = 1:length(js)
    k = find(lb(:,3) == js(j));
    patch(lb(k,1),lb(k,2),'k','facecolor',col(j),'facealpha',fa);
end

lb = xy705;
js = j705;
for j = 1:length(js)
    k = find(lb(:,3) == js(j));
    patch(lb(k,1),lb(k,2),'k','facecolor',col(j),'facealpha',fa);
end

lb = xy735;
js = j735;
for j = 1:length(js)
    k = find(lb(:,3) == js(j));
    patch(lb(k,1),lb(k,2),'k','facecolor',col(j),'facealpha',fa);
end

lb = xy76;
js = j76;
for j = 1:length(js)
    k = find(lb(:,3) == js(j));
    patch(lb(k,1),lb(k,2),'k','facecolor',col(j),'facealpha',fa);
end
%ax = [15.4953   17.9170   69.7239   70.6763];
ax = [11.1696   19.3428   68.3495   71.5639]
axis(ax)

plot(ltr,btr,'.k','markersize',10,'linestyle','-','Color','k','linewidth',2);
plot(ltr(j1),btr(j1),'.k','markersize',10);
plot(ltr(j2),btr(j2),'.r','markersize',20);
plot(ltr(j3),btr(j3),'.m','markersize',30);


