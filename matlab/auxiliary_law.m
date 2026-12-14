function v=auxiliary_law(x,y,mode)
% The same published-in-manuscript signed-power controller at each RHS call.
switch mode
    case 'linear'
        v=-2*x-2.5*y;
    case {'FT','FxT'}
        v=-2*sign(x).*abs(x).^(.65/1.35)-2.5*sign(y).*abs(y).^.65;
        if strcmp(mode,'FxT')
            v=v-.8*sign(x).*abs(x).^(1.35/.65)-.8*sign(y).*abs(y).^1.35;
        end
    otherwise
        error('Unknown mode: %s',mode);
end
end
