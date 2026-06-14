function zapisz_wykres(fig, nazwa_pliku)
    if ~exist('pictures', 'dir')
        mkdir('pictures');
    end

    set(fig, 'Units', 'centimeters', 'Position', [2 2 14 9]);
    
    ax = gca;
    if iscell(ax.XTickLabel) || isstring(ax.XTickLabel) || ischar(ax.XTickLabel)
        ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
    end
    if iscell(ax.YTickLabel) || isstring(ax.YTickLabel) || ischar(ax.YTickLabel)
        ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
    end
    [~, nameOnly] = fileparts(nazwa_pliku); 
    exportgraphics(fig, sprintf('pictures/%s.png', nameOnly), 'Resolution', 300);
    % exportgraphics(fig, sprintf('pictures/%s', nazwa_pliku), 'ContentType', 'vector');
end