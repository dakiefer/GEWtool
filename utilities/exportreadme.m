function exportreadme(fformat)
    % EXPORTREADME - Create HTML version of readme with exact GitHub formating.
    if nargin < 1
        fformat = "";
    end
    setenv('PATH', getenv('PATH')+":/opt/homebrew/bin:/usr/local/bin:/Library/TeX/texbin")
    cmdHTML = 'grip --export readme.md';
    % cmdPDF = "pandoc -s -f gfm -t html5 --metadata-file resourcesAndDeps/readme_format.yaml --metadata title="""" --pdf-engine wkhtmltopdf readme.md -o readme.pdf"; old export
    % keep figures where they appear in the text and scale them to 80 % such that 
    % Fig. 1 fits on the first page:
    latexHeader = "\usepackage{float,etoolbox}\floatplacement{figure}{H}\setlength{\intextsep}{6pt}" + ...
        "\AtBeginEnvironment{figure}{\let\origbounded\pandocbounded\renewcommand{\pandocbounded}[1]{\scalebox{0.9}{\origbounded{#1}}}}";
    cmdPDF = "pandoc -s --pdf-engine xelatex -V mainfont=""Source Sans 3"" -V monofontoptions=""Scale=0.8"" -V geometry:""left=2.5cm,right=2.5cm,top=1.5cm,bottom=1.5cm"" -V header-includes='" + latexHeader + "' readme.md -o readme.pdf";
    switch fformat
        case "html"
            system(cmdHTML);
        case "pdf"
            disp('Exporting to readme.pdf')
            system(cmdPDF); 
        otherwise
            disp('Exporting to readme.pdf')
            system(cmdPDF); 
    end
end
