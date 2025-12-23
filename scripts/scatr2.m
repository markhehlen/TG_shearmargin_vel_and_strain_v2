%% script on making a scatter plot with the r2 and 95% ci. 
%% will need to pass it two vectors of data, variable names, and a title

function fig = scatr2(x, y, xname, yname, figname)
    plot(x,y,'.', 'MarkerSize',8, 'color', 'black');
    title(figname);
    xlabel(xname);
    ylabel(yname);


    ind=~isnan(y);

    y=y(ind);
    x=x(ind);

    xlen=max(x)-min(x);
    ylen=max(y)-min(y);

    c=polyfit(x,y,1);
    R=corrcoef(x,y);
    r=sprintf('r = %0.4f', R(1,2));
    R2=R(2)^2;
    r2=sprintf('R^2 = %0.4f',R2);

    equ = sprintf('y = %.3f x + %.3f', c(1), c(2));
    xlim([min(x)-0.1*xlen max(x)+0.1*xlen]);
    ylim([min(y)-0.1*ylen max(y)+0.1*ylen]);

    text(min(x), max(y)+0.05*ylen, equ);
    text(((min(x)+max(x) )/2 ), max(y)+0.05*ylen, r);
    text(max(x)-0.1*xlen, max(y)+0.05*ylen, r2);

    y_est=polyval(c,x);

    ax= gca;
    ax.XRuler.Exponent=0;
    ax.YRuler.Exponent=0;
    
    hold on
    plot(x, y_est);
    
%{
    %%confindance interval
    N=size(y,1);
    yMean=mean(y);
    ySEM=std(y)/sqrt(N);
    CI95=tinv([0.025 0.975], N-1);
    yCI95=bsxfun(@times, ySEM, CI95(:));
    plot(x, yMean);
    plot(x, yCI95+yMean);
%}
    grid
    hold off

    path='./figs/scatter/';
    png='.png';
    outfile=append(path, figname, png);
    saveas(gcf, outfile);




end