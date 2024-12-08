function [] = plotSol(x,V,m,t)
    plot(x,V(1:m),'LineWidth',1);
    hold on
    plot(x,V(m+1:end),'r','LineWidth',1);
    title(['Numerical solution at t = ',num2str(t)]);
    legend('p','v')
    xlabel('x');
    ylim([-2 2])
    ax = gca;          % current axes
    ax.FontSize = 16;
    hold off
end