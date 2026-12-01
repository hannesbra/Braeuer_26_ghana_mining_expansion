# latexmkrc for the GIScience & Remote Sensing manuscript
# Building the main manuscript with latexmk (e.g. LaTeX Workshop in VS Code)
# first (re)compiles supplement.tex whenever it has changed, so that
# supplement.aux is current and \ref{} to "S" tables and figures resolve.
# Adapted from John Collins' xr example (latexmk maintainer).

# Report xr's "No file supplement.aux" as a missing file (older latexmk only).
push @file_not_found, '^No file\\s*(.+)\s*$';

add_cus_dep( 'tex', 'aux', 0, 'makeexternaldocument' );
sub makeexternaldocument {
    # Do not recurse into the document that is currently being built.
    if ( $root_filename ne $_[0] ) {
        return system( 'latexmk', '-pdf', '-interaction=nonstopmode', $_[0] );
    }
    return 0;
}
