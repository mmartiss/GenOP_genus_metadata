#!/usr/bin/env Rscript
# Annotate existing rectangular phylogenies with genome-level metadata.
# Run from the repository root; requires only ape (plus base R).

args <- commandArgs(trailingOnly = TRUE)
usage <- function() {
    cat(paste0(
        'Usage: Rscript scripts/10_annotate_genus_tree.r GENUS [options]\n',
        '  --metadata FILE         Standardized genome-level TSV\n',
        '  --representatives FILE  Representative Newick tree\n',
        '  --expanded FILE         Expanded Newick tree\n',
        '  --outdir DIR            Output directory (default: beside each tree)\n',
        '  --id-col NAME           Metadata genome accession column\n',
        '  --country-col NAME      Standardized country column\n',
        '  --clinical-col NAME     Explicit clinical status column\n',
        '  --gtdb-col NAME         GTDB species or taxonomy column\n',
        '  --ncbi-col NAME         NCBI species or taxonomy column\n'))
}
if (!length(args) || args[1] %in% c('-h', '--help')) {
    usage(); quit(status = if (length(args)) 0 else 1)
}
genus <- args[1]
if (!grepl('^[A-Za-z][A-Za-z0-9_]*$', genus)) stop('Invalid genus name.')
opt <- list()
valid <- c('metadata', 'representatives', 'expanded', 'outdir', 'id-col',
           'country-col', 'clinical-col', 'gtdb-col', 'ncbi-col')
rest <- args[-1]
if (length(rest) %% 2L != 0L) stop('Options must be --name VALUE pairs.')
if (length(rest)) for (i in seq(1L, length(rest), by = 2L)) {
    key <- sub('^--', '', rest[i])
    if (!startsWith(rest[i], '--') || !key %in% valid || !nzchar(rest[i+1L]))
        stop('Invalid option: ', rest[i])
    if (!is.null(opt[[key]])) stop('Repeated option: ', key)
    opt[[key]] <- rest[i+1L]
}
if (!requireNamespace('ape', quietly = TRUE))
    stop('Install ape first: install.packages("ape")')
info <- function(...) cat('[INFO] ', ..., '\n', sep = '')
warn <- function(...) warning(..., call. = FALSE, immediate. = TRUE)

# Find inputs without assuming one specific output directory for step 09.
roots <- c('data', 'results', 'output', 'outputs', 'trees', 'plots')
roots <- roots[dir.exists(roots)]
files <- unique(c(list.files('.', full.names = TRUE),
    unlist(lapply(roots, list.files, recursive = TRUE, full.names = TRUE))))
files <- files[file.exists(files) & !dir.exists(files)]
files <- unique(normalizePath(files, mustWork = TRUE))
check_path <- function(p) {
    if (!file.exists(p) || dir.exists(p)) stop('Input not found: ', p)
    normalizePath(p, mustWork = TRUE)
}
choose_file <- function(key, candidates, required = TRUE) {
    if (!is.null(opt[[key]])) return(check_path(opt[[key]]))
    if (length(candidates) > 1L)
        stop('Multiple candidates for --', key, ':\n', paste(candidates, collapse='\n'),
             '\nSpecify the correct file explicitly.')
    if (!length(candidates)) {
        if (required) stop('Cannot locate --', key, '. Supply the path explicitly.')
        return(NULL)
    }
    candidates[1]
}
fn <- tolower(basename(files))
meta <- choose_file('metadata', files[fn == tolower(paste0(genus, '_standardized_metadata.tsv'))])
genus_files <- files[startsWith(fn, paste0(tolower(genus), '_')) &
    grepl('\\.(nwk|newick|tree|tre|treefile)$', fn) &
    !grepl('annotated|metadata', fn)]
# Detect common names; explicit options handle different conventions.
expanded <- choose_file('expanded', genus_files[grepl('expand|all.genomes|genome.tree|full.tree',
    tolower(basename(genus_files)))], required = FALSE)
rep_tree <- choose_file('representatives', genus_files[grepl('representative|(^|[_-])rep([_.-]|$)',
    tolower(basename(genus_files))) & !grepl('expand|all.genomes|full.tree',
    tolower(basename(genus_files)))], required = FALSE)
if (is.null(expanded) && is.null(rep_tree))
    stop('No genus trees found. Use --expanded and/or --representatives.')
if (!is.null(expanded) && !is.null(rep_tree) && identical(expanded, rep_tree))
    stop('Expanded and representative inputs must be different files.')
if (is.null(expanded)) warn('Expanded tree not found; supply --expanded to include it.')
if (is.null(rep_tree)) warn('Representative tree not found; supply --representatives to include it.')
info('Metadata: ', meta)
m <- read.delim(meta, header = TRUE, sep = '\t', quote = '"', comment.char = '',
    colClasses = 'character', check.names = FALSE, na.strings = c('', 'NA'),
    stringsAsFactors = FALSE)
if (!nrow(m)) stop('Metadata table is empty.')
if (anyDuplicated(names(m))) stop('Duplicate metadata column names.')
info('Metadata rows: ', nrow(m))

clean <- function(x) {
    x <- trimws(as.character(x))
    x <- gsub('[[:space:]]+', ' ', x)
    x[is.na(x) | tolower(x) %in% c('', 'na', 'n/a', 'nan', 'null', 'none',
        'unknown', 'not available', 'not applicable', 'not collected',
        'not provided', 'not reported', 'missing', 'unspecified', 'missing: not provided',
        'missing: not collected', 'missing: not applicable', '-')] <- NA_character_
    x
}
col_key <- function(x) tolower(gsub('[^[:alnum:]]', '', x))
find_col <- function(key, candidates, required = TRUE) {
    if (!is.null(opt[[key]])) {
        if (!opt[[key]] %in% names(m)) stop('Column not found: ', opt[[key]])
        return(opt[[key]])
    }
    for (candidate in candidates) {
        hits <- names(m)[col_key(names(m)) == col_key(candidate)]
        if (length(hits) > 1L) stop('Ambiguous column for --', key, ': ', paste(hits, collapse=', '))
        if (length(hits)) return(hits[1])
    }
    if (required) stop('Cannot detect --', key, '. Available columns:\n', paste(names(m), collapse=', '))
    NULL
}

id_col <- find_col('id-col', c('gtdb_accession', 'genome_accession', 'assembly_accession', 'accession', 'genome_id'))
country_col <- find_col('country-col', c('country_standardized', 'standardized_country',
    'country_std', 'country_final', 'final_country', 'country', 'geography_country',
    'geo_country', 'geography_standardized', 'standardized_geography', 'geography_std',
    'geography_final', 'geography'))
clinical_col <- find_col('clinical-col', c('clinical_status_standardized', 'standardized_clinical_status',
    'clinical_status_std', 'clinical_status', 'is_clinical', 'clinical', 'clinical_classification',
    'clinical_source'), required = FALSE)
gtdb_col <- find_col('gtdb-col', c('gtdb_species', 'species_gtdb', 'gtdb_species_name', 'gtdb_taxonomy', 'species'))
ncbi_col <- find_col('ncbi-col', c('ncbi_species', 'species_ncbi', 'ncbi_species_name', 'ncbi_taxonomy'))
info('Genome ID column: ', id_col)
info('Country column: ', country_col)
info('GTDB species column: ', gtdb_col)
info('NCBI species column: ', ncbi_col)

# Retain assembly accession versions. Remove only GTDB's RS_/GB_ prefixes.
normalize_id <- function(x) sub('^(RS_|GB_)', '', clean(x))
ids <- normalize_id(m[[id_col]])
if (anyNA(ids)) stop('Missing genome accessions in metadata. Resolve before annotation.')
if (anyDuplicated(ids)) {
    duplicates <- unique(ids[duplicated(ids)])
    stop('Metadata must contain one row per genome. Duplicate IDs: ',
         paste(head(duplicates, 10), collapse=', '))
}

# Do not re-map geography here; preserve step 06 outputs, including conflicts.
country <- clean(m[[country_col]])
country[is.na(country)] <- 'Unknown'
if (any(grepl(':', country, fixed = TRUE)))
    warn('Country column contains colon-separated values; verify that step 06 supplied country-level values.')

# Exact controlled values only. Absence of evidence is not Non-clinical.
classify_clinical <- function(x, explicit = FALSE) {
    x <- tolower(clean(x))
    x <- gsub('[_-]+', ' ', x)
    x <- gsub('[[:space:]]+', ' ', x)
    yes <- c('clinical', 'clinical isolate', 'clinical sample', 'clinical specimen',
             'clinical infection', 'patient sample', 'patient specimen')
    no <- c('non clinical', 'nonclinical', 'non clinical isolate', 'non clinical sample',
            'non clinical specimen', 'environmental', 'environmental sample', 'environmental isolate',
            'soil', 'seawater', 'freshwater', 'surface water', 'river water', 'lake water')
    if (explicit) {
        yes <- c(yes, 'yes', 'true', 't', '1')
        no <- c(no, 'no', 'false', 'f', '0')
    }
    ans <- rep('Unknown', length(x))
    ans[x %in% yes] <- 'Clinical'
    ans[x %in% no] <- 'Non-clinical'
    ans
}
if (!is.null(clinical_col)) {
    info('Clinical status column: ', clinical_col)
    clinical <- classify_clinical(m[[clinical_col]], explicit = TRUE)
    clinical_evidence <- clean(m[[clinical_col]])
} else {
    # Use only standardized, controlled source categories; no keyword inference
    # from host, disease, tissue, blood, hospital or other ambiguous free text.
    source_keys <- c('sample_type_standardized', 'standardized_sample_type', 'sample_type_std',
        'sample_type_final', 'final_sample_type', 'sample_type',
        'isolation_source_standardized', 'standardized_isolation_source', 'isolation_source_std',
        'isolation_source_final', 'final_isolation_source', 'isolation_source',
        'environment_standardized', 'standardized_environment', 'environment_std',
        'environment_final', 'final_environment', 'environment')
    # Choose at most one version of each source field, preferring standardized values.
    source_cols <- unlist(lapply(split(source_keys, rep(1:3, each = 6)), function(keys) {
        hits <- find_col('source-unused', keys, required = FALSE)
        if (is.null(hits)) character(0) else hits
    }), use.names = FALSE)
    if (!length(source_cols)) {
        warn('No clinical status or recognized source columns; all clinical annotations are Unknown.')
        clinical <- rep('Unknown', nrow(m))
        clinical_evidence <- rep(NA_character_, nrow(m))
    } else {
        info('Clinical fallback columns: ', paste(source_cols, collapse=', '))
        states <- do.call(cbind, lapply(source_cols, function(s) classify_clinical(m[[s]])))
        y <- rowSums(states == 'Clinical') > 0
        n <- rowSums(states == 'Non-clinical') > 0
        clinical <- ifelse(y & !n, 'Clinical', ifelse(n & !y, 'Non-clinical', 'Unknown'))
        clinical_evidence <- vapply(seq_len(nrow(m)), function(i) {
            paste(paste0(source_cols, '=', vapply(source_cols, function(s) {
                z <- clean(m[[s]][i]); ifelse(is.na(z), '', z)
            }, character(1))), collapse='; ')
        }, character(1))
        info('Conflicting clinical evidence (set to Unknown): ', sum(y & n))
    }
}

# Ecological origin: conservative mapping of standardized source values.
# Only exact, normalized values are mapped. A generic host-associated or
# clinical designation alone does not identify the ecological origin.
# Keep the source evidence in the output TSV for review and mapping refinement.
origin_aliases <- list(
    Human = c('human', 'homo sapiens', 'human associated', 'human host',
              'human derived', 'human sample', 'human clinical sample', 'human clinical'),
    Animal = c('animal', 'animal associated', 'animal host', 'animal derived',
               'animal sample', 'non human animal', 'mammal', 'bird', 'fish',
               'bos taurus', 'sus scrofa', 'mus musculus', 'rattus norvegicus',
               'gallus gallus', 'dog', 'cat', 'cattle', 'pig', 'chicken'),
    Plant = c('plant', 'plant associated', 'plant host', 'plant derived',
              'plant tissue', 'plant sample', 'rhizosphere', 'phyllosphere',
              'plant root', 'plant leaf'),
    Insect = c('insect', 'insect associated', 'insect host', 'insect derived',
               'aphid', 'aphids', 'mosquito', 'fly', 'bee', 'beetle',
               'acyrthosiphon pisum', 'apis mellifera', 'drosophila melanogaster'),
    Soil = c('soil', 'soil associated', 'soil sample', 'forest soil',
             'agricultural soil', 'garden soil'),
    Water = c('water', 'aquatic', 'aquatic environment', 'water associated',
              'water sample', 'freshwater', 'fresh water', 'seawater', 'sea water',
              'marine water', 'marine environment', 'river water', 'lake water',
              'surface water', 'groundwater', 'drinking water', 'wastewater',
              'waste water', 'sewage'),
    'Built environment' = c('built environment', 'built environment associated',
                            'indoor environment', 'hospital environment',
                            'hospital surface', 'indoor surface', 'industrial environment'),
    Food = c('food', 'food associated', 'food sample', 'food product',
             'food derived', 'dairy product', 'fermented food')
)
origin_key <- function(x) {
    x <- tolower(clean(x))
    trimws(gsub('[[:space:]]+', ' ', gsub('[_-]+', ' ', x)))
}
origin_lookup <- setNames(rep(names(origin_aliases), lengths(origin_aliases)),
                          origin_key(unlist(origin_aliases, use.names = FALSE)))
if (anyDuplicated(names(origin_lookup))) stop('Duplicate ecological origin aliases.')
origin_colors <- c(Human = '#D55E00', Animal = '#CC79A7', Plant = '#009E73',
                   Insect = '#E69F00', Soil = '#795548', Water = '#0072B2',
                   'Built environment' = '#7353BA', Food = '#56B4E9',
                   'Mixed evidence' = '#343434', Unknown = '#BDBDBD')
origin_fields <- list(
    ecology = c('ecology', 'ecology_standardized', 'standardized_ecology'),
    host = c('host', 'host_standardized', 'standardized_host'),
    isolation_source = c('isolation_source', 'isolation_source_standardized', 'standardized_isolation_source'),
    environment = c('environment', 'environment_standardized', 'standardized_environment')
)
origin_cols <- unlist(lapply(origin_fields, function(keys)
    find_col('origin-unused', keys, required = FALSE)), use.names = FALSE)
origin <- rep('Unknown', nrow(m))
origin_evidence <- rep(NA_character_, nrow(m))
if (length(origin_cols)) {
    info('Ecological origin columns: ', paste(origin_cols, collapse = ', '))
    raw_origin <- lapply(origin_cols, function(col) clean(m[[col]]))
    mapped_origin <- lapply(raw_origin, function(x) unname(origin_lookup[origin_key(x)]))
    for (i in seq_len(nrow(m))) {
        raw <- vapply(raw_origin, function(x) x[i], character(1))
        mapped <- vapply(mapped_origin, function(x) x[i], character(1))
        categories <- unique(mapped[!is.na(mapped)])
        # Insect is a more specific animal category, not contradictory evidence.
        if ('Insect' %in% categories) categories <- setdiff(categories, 'Animal')
        origin[i] <- if (!length(categories)) 'Unknown' else
            if (length(categories) == 1L) categories[1] else 'Mixed evidence'
        present <- !is.na(raw)
        if (any(present)) origin_evidence[i] <- paste(
            paste0(origin_cols[present], '=', raw[present], ' [',
                   ifelse(is.na(mapped[present]), 'unmapped', mapped[present]), ']'),
            collapse = '; ')
    }
} else {
    warn('No ecological source columns found; ecological origin set to Unknown.')
}
info('Ecological origin: ', paste(names(table(origin)), table(origin), collapse = '; '))

# Extract species rank if input is a full GTDB/NCBI taxonomy string.
# Preserve GTDB species suffixes (_A, _B, etc.).
extract_species <- function(x) {
    x <- clean(x)
    vapply(x, function(z) {
        if (is.na(z)) return(NA_character_)
        ranks <- trimws(strsplit(z, ';', fixed = TRUE)[[1]])
        sp <- ranks[startsWith(ranks, 's__')]
        if (length(sp) == 1L) z <- sub('^s__', '', sp)
        else if (length(sp) > 1L || length(ranks) > 1L || grepl('^[dpcofg]__', z))
            return(NA_character_)
        z <- clean(z)
        if (is.na(z) || !grepl('^[[:alpha:]][[:alnum:]_.-]* [^ ]+', z) ||
            grepl('(^| )(sp\\.?|spp\\.?|bacterium|uncultured|unclassified|unknown|unidentified)( |$)',
                  tolower(z))) return(NA_character_)
        z
    }, character(1), USE.NAMES = FALSE)
}
gtdb_species <- extract_species(m[[gtdb_col]])
ncbi_species <- extract_species(m[[ncbi_col]])
agreement <- ifelse(is.na(gtdb_species) | is.na(ncbi_species), 'Unknown',
    ifelse(tolower(gtdb_species) == tolower(ncbi_species), 'Match', 'Mismatch'))

# Stable colours shared across both trees, based on the full metadata table.
country_levels <- sort(unique(country[country != 'Unknown']), method = 'radix')
country_colors <- if (length(country_levels)) setNames(
    grDevices::hcl.colors(length(country_levels), 'Dark 3'), country_levels) else character(0)
country_colors <- c(country_colors, Unknown = '#BDBDBD')
clinical_colors <- c(Clinical = '#C74444', 'Non-clinical' = '#31936A', Unknown = '#BDBDBD')
agreement_colors <- c(Match = '#31936A', Mismatch = '#C74444', Unknown = '#BDBDBD')

# One shared palette for GTDB and NCBI. GTDB names come first to retain
# existing colour assignments whenever the palette algorithm permits it.
# Case-insensitive keys match the taxonomy agreement calculation; suffixes remain.
gtdb_levels <- sort(unique(gtdb_species[!is.na(gtdb_species)]), method = 'radix')
ncbi_levels <- sort(unique(ncbi_species[!is.na(ncbi_species)]), method = 'radix')
species_levels <- c(gtdb_levels, ncbi_levels)
species_levels <- species_levels[!duplicated(tolower(species_levels))]
make_species_colors <- function(n) {
    if (!n) return(character(0))
    grid <- expand.grid(h = seq(0, 345, by = 15), l = c(40, 58, 76), c = c(45, 70))
    candidates <- unique(grDevices::hcl(grid$h, grid$c, grid$l, fixup = TRUE))
    if (n > length(candidates)) return(grDevices::hcl.colors(n, 'Dynamic'))
    lab <- grDevices::convertColor(t(grDevices::col2rgb(candidates)) / 255,
                                   from = 'sRGB', to = 'Lab')
    chosen <- integer(n)
    chosen[1] <- which.max(lab[, 2])
    nearest <- rep(Inf, length(candidates))
    for (i in seq_len(n)) {
        if (i > 1L) chosen[i] <- which.max(nearest)
        delta <- sweep(lab, 2L, lab[chosen[i], ], FUN = '-')
        nearest <- pmin(nearest, rowSums(delta ^ 2))
        nearest[chosen[seq_len(i)]] <- -Inf
    }
    candidates[chosen]
}
species_colors <- c(setNames(make_species_colors(length(species_levels)), species_levels),
                    Unknown = '#BDBDBD')
species_track <- function(ann, column = 'gtdb_species') {
    values <- ann[[column]]
    # Use the same canonical name for both taxonomies, including case variants.
    values <- species_levels[match(tolower(values), tolower(species_levels))]
    values[is.na(values)] <- 'Unknown'
    values
}


# Match first by complete tip identifier. If a tree label includes an accession
# plus a species name, allow a unique, versioned accession token as a fallback.
match_tips <- function(labels) {
    idx <- match(normalize_id(labels), ids)
    for (i in which(is.na(idx))) {
        hits <- regmatches(labels[i], gregexpr('(?:RS_|GB_)?GC[AF]_[0-9]+\\.[0-9]+',
            labels[i], perl = TRUE))[[1]]
        if (length(hits) == 1L) idx[i] <- match(normalize_id(hits), ids)
    }
    idx
}

# Draw the same rectangular tree on PDF and PNG graphics devices.
# Representative labels are always placed BEFORE the metadata tracks.
plot_tree_panel <- function(tree, ann, title_text, labelled) {
    n <- length(tree$tip.label)
    par(mar = c(5.5, 1.5, 3, 1.5), xpd = NA)
    use_lengths <- !is.null(tree$edge.length)
    if (use_lengths && (any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)))
        stop('Tree contains invalid branch lengths: ', title_text)
    depth <- if (use_lengths) max(ape::node.depth.edgelength(tree)) else max(ape::node.depth(tree, method = 2))
    if (!is.finite(depth) || depth <= 0) {
        use_lengths <- FALSE
        depth <- max(ape::node.depth(tree, method = 2))
        warn('Zero-length tree plotted with equal display branch lengths: ', title_text)
    }
    if (depth <= 0) depth <- 1

    # Reserve label space before plotting. Measure the actual rendered
    # text after ape initializes the plot, then shrink it only if necessary.
    label_cex <- 0.75
    label_fraction <- if (labelled) 0.32 else 0
    # The expanded tree gets two species tracks and an ecological origin track.
    span <- depth * (if (labelled) 1.65 else 2.25) / (1 - label_fraction)
    label_space <- span * label_fraction
    ape::plot.phylo(tree, type = 'phylogram', direction = 'rightwards',
        use.edge.length = use_lengths, show.tip.label = FALSE, show.node.label = FALSE,
        edge.width = if (labelled) 0.8 else 0.35, no.margin = FALSE,
        x.lim = c(0, span), y.lim = c(0.5, n + 0.5), main = title_text)
    coords <- get('last_plot.phylo', envir = getFromNamespace('.PlotPhyloEnv', 'ape'))
    yy <- coords$yy[seq_len(n)]
    xx <- coords$xx[seq_len(n)]
    label_start <- max(xx) + depth * 0.025
    start <- label_start + label_space + depth * 0.025
    step <- depth * 0.18
    w <- depth * 0.145
    vals <- list(ann$country, ann$clinical, ann$taxonomy_agreement)
    palettes <- list(country_colors, clinical_colors, agreement_colors)
    headers <- c('Country', 'Clinical', 'GTDB = NCBI')
    if (!labelled) {
        vals <- c(vals, list(species_track(ann, 'gtdb_species'),
                             species_track(ann, 'ncbi_species'), ann$ecological_origin))
        palettes <- c(palettes, list(species_colors, species_colors, origin_colors))
        headers <- c(headers, 'GTDB species', 'NCBI species', 'Ecological origin')
    }

    # Guide lines end before the sample names, so no line runs through text.
    segments(xx, yy, if (labelled) label_start - depth * 0.008 else start,
             yy, col = '#D9D9D9', lwd = 0.25)
    if (labelled) {
        label_width <- max(strwidth(tree$tip.label, cex = label_cex))
        if (is.finite(label_width) && label_width > label_space * 0.95)
            label_cex <- label_cex * label_space * 0.95 / label_width
        text(label_start, yy, labels = tree$tip.label,
             adj = c(0, 0.5), cex = label_cex)
    }
    for (j in seq_along(vals)) {
        left <- start + (j - 1L) * step
        rect(left, yy - 0.48, left + w, yy + 0.48,
             col = unname(palettes[[j]][vals[[j]]]), border = NA)
        # Place names in the bottom margin, independent of the tip count.
        header_cex <- min(0.85, 0.85 * (step * 0.90) /
            strwidth(headers[j], cex = 0.85))
        mtext(headers[j], side = 1, line = 0.8, at = left + w / 2,
              adj = 0.5, cex = header_cex, font = 2)
    }
    if (use_lengths && depth > 0) {
        scale <- 10^floor(log10(depth / 4))
        ape::add.scale.bar(x = 0, y = 0.65, length = scale, cex = 0.7, lwd = 1)
    }
    mtext(paste(n, 'genomes | Rectangular layout | Existing root retained'), side = 1,
          line = 3.5, cex = 0.7)
}

# Build legend sections from the categories actually present in this tree.
# A variable-height panel keeps all categories on the same PDF/PNG page.
legend_sections <- function(ann, labelled) {
    present <- function(palette, values) {
        palette[names(palette) %in% unique(values)]
    }
    sections <- list(Country = present(country_colors, ann$country))
    if (!labelled) {
        sections[['Species (GTDB / NCBI)']] <- present(species_colors,
            c(species_track(ann, 'gtdb_species'), species_track(ann, 'ncbi_species')))
        sections[['Ecological origin']] <- present(origin_colors, ann$ecological_origin)
    }
    sections
}
legend_columns <- function(n, labelled) min(n, if (labelled) 3L else 4L)
legend_section_height <- function(n, labelled) {
    if (!n) return(0)
    0.48 + 0.23 * ceiling(n / legend_columns(n, labelled))
}
get_legend_height <- function(sections, labelled) {
    1.65 + sum(vapply(sections, function(p) {
        legend_section_height(length(p), labelled)
    }, numeric(1))) + 0.20
}

plot_combined_legend_panel <- function(sections, labelled, legend_height) {
    par(mar = c(0, 0, 0, 0), xpd = FALSE)
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, legend_height), xaxs = 'i', yaxs = 'i')
    text(0.5, legend_height - 0.20, 'Annotation legend', font = 2, cex = 1.1)
    # Use physical-size swatches so they are not stretched by the plot aspect ratio.
    box_w <- 0.11 / par('pin')[1]
    box_h <- 0.11 * legend_height / par('pin')[2]
    draw_key <- function(x, y, label, color, max_width, italic = FALSE) {
        rect(x, y - box_h / 2, x + box_w, y + box_h / 2,
             col = unname(color), border = NA)
        tx <- x + box_w + 0.008
        available <- max_width - box_w - 0.012
        face <- if (italic && label != 'Unknown') 3 else 1
        cex <- 0.82
        tw <- strwidth(label, cex = cex, font = face)
        if (tw > available) cex <- cex * available / tw
        text(tx, y, label, adj = c(0, 0.5), cex = cex, font = face)
    }
    draw_status <- function(x, heading, palette) {
        text(x, legend_height - 0.53, heading, adj = c(0, 0.5), font = 2, cex = 0.95)
        for (i in seq_along(palette))
            draw_key(x, legend_height - 0.65 - i * 0.23,
                     names(palette)[i], palette[i], 0.45)
    }
    draw_status(0.035, 'Clinical', clinical_colors)
    draw_status(0.52, 'GTDB / NCBI species', agreement_colors)

    top <- legend_height - 1.65
    for (heading in names(sections)) {
        palette <- sections[[heading]]
        n <- length(palette)
        if (!n) next
        cols <- legend_columns(n, labelled)
        rows <- ceiling(n / cols)
        col_width <- 0.93 / cols
        text(0.035, top - 0.12, heading, adj = c(0, 0.5), font = 2, cex = 0.95)
        for (j in seq_along(palette)) {
            col_idx <- (j - 1L) %/% rows
            row_idx <- (j - 1L) %% rows
            x <- 0.035 + col_idx * col_width
            y <- top - 0.36 - row_idx * 0.23
            draw_key(x, y, names(palette)[j], palette[j], col_width,
                     italic = identical(heading, 'Species (GTDB / NCBI)'))
        }
        top <- top - legend_section_height(n, labelled)
    }
}

plot_annotated <- function(tree, ann, prefix, title_text, labelled) {
    n <- length(tree$tip.label)
    tree_height <- if (labelled) max(8, n * 0.19 + 3) else max(12, min(55, n * 0.018 + 3))
    sections <- legend_sections(ann, labelled)
    legend_height <- get_legend_height(sections, labelled)
    total_height <- tree_height + legend_height
    width <- if (labelled) 16 else 17.5

    draw_full_page <- function() {
        layout(matrix(c(1, 2), nrow = 2, byrow = TRUE),
               heights = c(tree_height, legend_height))
        plot_tree_panel(tree, ann, title_text, labelled)
        plot_combined_legend_panel(sections, labelled, legend_height)
    }

    grDevices::pdf(paste0(prefix, '.pdf'), width = width, height = total_height,
                   useDingbats = FALSE, onefile = TRUE)
    tryCatch(draw_full_page(), finally = grDevices::dev.off())

    dpi <- min(300, floor(16000 / max(width, total_height)))
    open_png <- function(path, w, h, res) {
        opts <- list(filename = path, width = w, height = h, units = 'in',
                     res = res, bg = 'white')
        if (capabilities('cairo')) opts$type <- 'cairo'
        do.call(grDevices::png, opts)
    }
    open_png(paste0(prefix, '.png'), width, total_height, dpi)
    tryCatch(draw_full_page(), finally = grDevices::dev.off())
}

annotate_tree <- function(path, kind) {
    if (is.null(path)) return(invisible(NULL))
    info('Reading ', kind, ' tree: ', path)
    tree <- ape::read.tree(path)
    if (!inherits(tree, 'phylo') || length(tree$tip.label) < 2L)
        stop('Expected one Newick phylo tree with at least two tips: ', path)
    if (anyDuplicated(tree$tip.label)) stop('Duplicate tree tip labels: ', path)
    if (!ape::is.rooted(tree)) warn('Tree is not recognized as rooted; keeping existing topology: ', path)
    idx <- match_tips(tree$tip.label)
    matched <- !is.na(idx)
    if (!any(matched)) stop('No tree tips matched genome metadata. Inspect tree labels and --id-col: ', path)
    if (anyDuplicated(idx[matched])) stop('Multiple tree tips match the same metadata genome: ', path)
    ann <- data.frame(tip_label = tree$tip.label, genome_accession = m[[id_col]][idx],
        metadata_matched = matched, country = country[idx], clinical = clinical[idx],
        clinical_evidence = clinical_evidence[idx], gtdb_species = gtdb_species[idx],
        ncbi_species = ncbi_species[idx], taxonomy_agreement = agreement[idx],
        ecological_origin = origin[idx], origin_evidence = origin_evidence[idx],
        stringsAsFactors = FALSE)
    for (s in c('country', 'clinical', 'taxonomy_agreement', 'ecological_origin')) ann[[s]][!matched] <- 'Unknown'
    info('Tips: ', nrow(ann), '; matched: ', sum(matched), '; unmatched: ', sum(!matched))
    if (any(!matched)) warn('Unmatched tips retained as Unknown; inspect output metadata TSV.')
    info('Clinical: ', paste(names(table(ann$clinical)), table(ann$clinical), collapse='; '))
    info('Taxonomy: ', paste(names(table(ann$taxonomy_agreement)), table(ann$taxonomy_agreement), collapse='; '))
    outdir <- if (is.null(opt$outdir)) dirname(path) else opt$outdir
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    prefix <- file.path(outdir, paste0(genus, '_', kind, '_annotated'))
    write.table(ann, paste0(prefix, '_metadata.tsv'), sep = '\t', quote = TRUE,
        row.names = FALSE, na = '')
    plot_annotated(tree, ann, prefix, paste(genus, '-', kind, 'tree'),
                   labelled = identical(kind, 'representatives'))
    info('Written: ', prefix, '.pdf')
    info('Written: ', prefix, '.png')
    info('Legend is embedded in the same PDF/PNG figure.')
    info('Written: ', prefix, '_metadata.tsv')
}
annotate_tree(rep_tree, 'representatives')
annotate_tree(expanded, 'expanded')
info('Done.')
