import json
from enum import Enum
from pathlib import Path

import typer
from rich import box
from rich.console import Console
from rich.panel import Panel
from rich.progress import BarColumn, Progress, SpinnerColumn, TextColumn, TimeRemainingColumn
from rich.table import Table
from rich.tree import Tree

app = typer.Typer(help="🧬 Tiny - DNA Sequence Analysis Tool")
console = Console()


def _version_callback(value: bool):
    if value:
        from tiny import __version__

        typer.echo(f"tiny {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: bool = typer.Option(
        False,
        "--version",
        "-V",
        callback=_version_callback,
        is_eager=True,
        help="Show version and exit.",
    ),
):
    """Tiny — DNA sequence analysis CLI."""


class AlignmentMode(str, Enum):
    global_align = "global"
    local = "local"
    semi_global = "semi-global"


def create_analysis_table(title: str) -> Table:
    """Create a styled table for analysis results."""
    table = Table(
        title=title,
        box=box.ROUNDED,
        header_style="bold cyan",
        title_style="bold magenta",
        border_style="blue",
        show_edge=True,
    )
    return table


def show_progress(description: str):
    """Create a progress context manager."""
    return Progress(
        SpinnerColumn(),
        TextColumn("[bold blue]{task.description}"),
        BarColumn(style="cyan"),
        TimeRemainingColumn(),
        console=console,
    )


@app.command()
def analyze(
    sequences: list[str] = typer.Argument(None),
    input_file: Path | None = typer.Option(
        None, "--input", "-i", help="Input file (FASTA, FASTQ, GenBank, EMBL)"
    ),
    output: Path | None = typer.Option(None, "--output", "-o", help="Output file for results"),
    format_info: bool = typer.Option(
        False, "--format-info", help="Show additional format-specific information"
    ),
    feature_limit: int = typer.Option(
        5, "--feature-limit", "-fl", help="Number of features to display per type (0 for all)"
    ),
    feature_type: str = typer.Option(
        None, "--feature-type", "-ft", help="Filter features by type (e.g., CDS, gene, tRNA)"
    ),
    save_features: bool = typer.Option(
        False, "--save-features", "-sf", help="Save complete feature information to a separate file"
    ),
):
    """✨ Analyze DNA sequences and display comprehensive results."""
    from tiny.core.analysis import analyze_sequences
    from tiny.core.formats import FormatHandler
    from tiny.core.sequence import DNASequence
    from tiny.core.utils import save_results

    try:
        with show_progress("Analyzing sequences") as progress:
            task = progress.add_task("Processing...", total=100)

            if input_file:
                records = FormatHandler.read_file(input_file)
                progress.update(task, advance=30)

                table = create_analysis_table(f"Sequence Analysis Results: {input_file.name}")
                table.add_column("ID", style="cyan")
                table.add_column("Length", justify="right", style="magenta")
                table.add_column("GC Content", justify="right", style="green")
                table.add_column("Molecular Weight", justify="right", style="yellow")

                if format_info:
                    table.add_column("Additional Info", style="blue")

                progress.update(task, advance=20)

                results = []
                for record in records:
                    dna_seq = DNASequence(record.sequence)
                    result = analyze_sequences([dna_seq])[0]
                    results.append(result)

                    row = [
                        record.id,
                        str(result.length),
                        f"{result.gc_content:.2f}%",
                        f"{result.molecular_weight:.2f}",
                    ]

                    if format_info:
                        info = []
                        if record.features:
                            info.append(f"Features: {len(record.features)}")
                        if record.quality_scores:
                            avg_quality = sum(record.quality_scores) / len(record.quality_scores)
                            info.append(f"Avg Quality: {avg_quality:.2f}")
                        if record.metadata:
                            for key, value in record.metadata.items():
                                info.append(f"{key}: {value}")
                        row.append("\n".join(info))

                    table.add_row(*row)

                progress.update(task, advance=20)

                console.print()
                console.rule("[bold blue]Analysis Complete", style="blue")
                console.print()
                console.print(table)

                if format_info and any(r.features for r in records):
                    # Group features by type
                    feature_types = {}
                    for record in records:
                        if record.features:
                            for feature in record.features:
                                feat_type = feature["type"]
                                if feature_type and feat_type != feature_type:
                                    continue
                                if feat_type not in feature_types:
                                    feature_types[feat_type] = []
                                feature_types[feat_type].append((record.id, feature))

                    # Show summary table
                    console.print()
                    summary_table = Table(title="Feature Type Summary", box=box.ROUNDED)
                    summary_table.add_column("Feature Type", style="cyan")
                    summary_table.add_column("Count", justify="right", style="magenta")

                    for feat_type, features in sorted(feature_types.items()):
                        summary_table.add_row(feat_type, str(len(features)))

                    console.print(summary_table)

                    # Add detailed feature tree
                    console.print()
                    feature_tree = Tree("🧬 [bold cyan]Detailed Features Overview")

                    for feat_type, features in sorted(feature_types.items()):
                        type_node = feature_tree.add(f"[blue]{feat_type} ({len(features)})")
                        # Show features based on limit
                        display_features = (
                            features if feature_limit == 0 else features[:feature_limit]
                        )
                        for record_id, feature in display_features:
                            feature_info = f"[green]{record_id} at {feature['location']}"
                            if feature["qualifiers"]:
                                # Show all qualifiers
                                feature_node = type_node.add(feature_info)
                                for key, value in feature["qualifiers"].items():
                                    feature_node.add(f"[yellow]{key}: {value}")
                            else:
                                type_node.add(feature_info)

                        if feature_limit > 0 and len(features) > feature_limit:
                            type_node.add(f"[yellow]... and {len(features) - feature_limit} more")

                    console.print(feature_tree)

                    # Save complete feature information if requested
                    if save_features:
                        features_output = (
                            output.parent / f"{output.stem}_features.json"
                            if output
                            else Path("features.json")
                        )
                        with open(features_output, "w") as f:
                            feature_data = {
                                feat_type: [
                                    {
                                        "record_id": record_id,
                                        "location": str(feature["location"]),
                                        "qualifiers": feature["qualifiers"],
                                    }
                                    for record_id, feature in features
                                ]
                                for feat_type, features in feature_types.items()
                            }
                            json.dump(feature_data, f, indent=2)
                        console.print(
                            f"\n[green]Complete feature information saved to:[/green] {features_output}"
                        )

                progress.update(task, advance=30)

            else:
                results = analyze_sequences([DNASequence(seq) for seq in sequences])
                progress.update(task, advance=50)

                table = create_analysis_table("Direct Sequence Analysis")
                table.add_column("Sequence", style="cyan")
                table.add_column("Length", justify="right", style="magenta")
                table.add_column("GC Content", justify="right", style="green")
                table.add_column("Molecular Weight", justify="right", style="yellow")

                for result in results:
                    table.add_row(
                        f"{str(result.sequence)[:30]}{'...' if len(str(result.sequence)) > 30 else ''}",
                        str(result.length),
                        f"{result.gc_content:.2f}%",
                        f"{result.molecular_weight:.2f}",
                    )

                progress.update(task, advance=30)

                console.print()
                console.rule("[bold blue]Analysis Complete", style="blue")
                console.print()
                console.print(table)

            if output:
                save_results(results, output)
                console.print(f"\n[green]Results saved to:[/green] {output}")

    except Exception as e:
        console.print(f"\n[red bold]Error:[/red bold] {e!s}")
        raise typer.Exit(1) from e


@app.command()
def compare(
    sequence1: str = typer.Argument(..., help="First DNA sequence"),
    sequence2: str = typer.Argument(..., help="Second DNA sequence"),
    input_file: Path | None = typer.Option(
        None, "--input", "-i", help="Input file containing sequences to compare"
    ),
):
    """🔍 Compare two DNA sequences for mutations and similarities."""
    from tiny.core.analysis import compare_sequences
    from tiny.core.formats import FormatHandler
    from tiny.core.sequence import DNASequence

    try:
        with show_progress("Comparing sequences") as progress:
            task = progress.add_task("Processing...", total=100)

            if input_file:
                records = FormatHandler.read_file(input_file)
                if len(records) < 2:
                    raise ValueError("Input file must contain at least two sequences")
                sequence1 = records[0].sequence
                sequence2 = records[1].sequence

            progress.update(task, advance=50)
            comparison = compare_sequences(DNASequence(sequence1), DNASequence(sequence2))
            progress.update(task, advance=50)

            console.print()
            console.rule("[bold blue]Comparison Results", style="blue")
            console.print()

            # Create comparison results panel
            results_table = Table(show_header=False, box=box.SIMPLE)
            results_table.add_column(style="cyan")
            results_table.add_column(style="green")
            results_table.add_row("Identity:", f"{comparison.identity:.2f}%")
            results_table.add_row("Alignment Score:", f"{comparison.alignment_score}")

            console.print(
                Panel(results_table, title="[bold cyan]Sequence Comparison", border_style="blue")
            )

            if comparison.mutations:
                mutations_table = Table(title="Mutations Found", box=box.ROUNDED)
                mutations_table.add_column("Position", style="cyan", justify="right")
                mutations_table.add_column("Original", style="red")
                mutations_table.add_column("Mutated", style="green")

                for mut in comparison.mutations:
                    mutations_table.add_row(str(mut.position), mut.original, mut.mutated)

                console.print()
                console.print(mutations_table)

    except Exception as e:
        console.print(f"\n[red bold]Error:[/red bold] {e!s}")
        raise typer.Exit(1) from e


@app.command()
def align(
    sequence1: str = typer.Argument(..., help="First DNA sequence"),
    sequence2: str = typer.Argument(..., help="Second DNA sequence"),
    mode: AlignmentMode = typer.Option(AlignmentMode.global_align, help="Alignment mode"),
):
    """Perform sequence alignment with detailed visualization."""
    from tiny.core.advanced import AdvancedAnalysis

    try:
        with show_progress("Performing alignment") as progress:
            task = progress.add_task("Processing...", total=100)

            progress.update(task, advance=50)
            result = AdvancedAnalysis.align_sequences(sequence1, sequence2, mode)
            progress.update(task, advance=50)

            console.print()
            console.rule("[bold blue]Alignment Results", style="blue")
            console.print()

            # Create alignment statistics panel
            stats_table = Table(show_header=False, box=box.SIMPLE)
            stats_table.add_column(style="cyan")
            stats_table.add_column(style="green")
            stats_table.add_row("Mode:", f"[blue]{mode}[/blue]")
            stats_table.add_row("Score:", f"{result.alignment_score:.2f}")
            stats_table.add_row("Identity:", f"{result.identity:.2f}%")
            stats_table.add_row("Gaps:", str(result.gaps))

            console.print(
                Panel(stats_table, title="[bold cyan]Alignment Statistics", border_style="blue")
            )

            # Show alignment visualization
            console.print()
            alignment_panel = Panel(
                f"[cyan]Sequence 1:[/cyan] {result.aligned_seq1}\n"
                f"[cyan]Sequence 2:[/cyan] {result.aligned_seq2}",
                title="[bold cyan]Alignment Visualization",
                border_style="blue",
            )
            console.print(alignment_panel)

    except Exception as e:
        console.print(f"\n[red bold]Error:[/red bold] {e!s}")
        raise typer.Exit(1) from e


@app.command()
def find_motifs(
    sequences: list[str] = typer.Argument(None),
    input_file: Path | None = typer.Option(None, "--input", "-i"),
    motif_length: int = typer.Option(6, "--length", "-l"),
    min_frequency: int = typer.Option(2, "--min-freq", "-m"),
):
    """Find common motifs in DNA sequences."""
    from tiny.core.advanced import AdvancedAnalysis
    from tiny.core.formats import FormatHandler

    try:
        with show_progress("Finding motifs") as progress:
            task = progress.add_task("Processing...", total=100)

            if input_file:
                sequences = [str(record.sequence) for record in FormatHandler.read_file(input_file)]
            elif not sequences:
                raise ValueError("Please provide sequences or an input file")

            progress.update(task, advance=50)
            motifs = AdvancedAnalysis.find_motifs(sequences, motif_length, min_frequency)
            progress.update(task, advance=50)

            console.print()
            console.rule("[bold blue]Motif Analysis Results", style="blue")
            console.print()

            table = create_analysis_table("Found Motifs")
            table.add_column("Motif", style="cyan")
            table.add_column("Frequency", justify="right", style="magenta")
            table.add_column("Consensus Score", justify="right", style="green")
            table.add_column("Positions", style="yellow")

            for motif in motifs:
                table.add_row(
                    motif.motif,
                    str(motif.frequency),
                    f"{motif.consensus_score:.3f}",
                    ", ".join(map(str, motif.positions)),
                )

            console.print(table)

    except Exception as e:
        console.print(f"\n[red bold]Error:[/red bold] {e!s}")
        raise typer.Exit(1) from e


@app.command()
def find_regulatory(
    sequence: str = typer.Argument(..., help="DNA sequence to analyze"),
):
    """🧬 Find potential regulatory elements in a DNA sequence."""
    from tiny.core.advanced import AdvancedAnalysis

    try:
        with show_progress("Analyzing regulatory elements") as progress:
            task = progress.add_task("Processing...", total=100)

            progress.update(task, advance=50)
            elements = AdvancedAnalysis.find_regulatory_elements(sequence)
            progress.update(task, advance=50)

            console.print()
            console.rule("[bold blue]Regulatory Elements Analysis", style="blue")
            console.print()

            found_elements = False
            for element_type, findings in elements.items():
                if findings:
                    found_elements = True
                    table = create_analysis_table(element_type.replace("_", " ").title())
                    table.add_column("Position", style="cyan", justify="right")
                    table.add_column("Sequence", style="green")

                    for pos, seq in findings:
                        table.add_row(str(pos), seq)

                    console.print(table)
                    console.print()

            if not found_elements:
                console.print("[yellow]No regulatory elements found in the sequence.[/yellow]")

    except Exception as e:
        console.print(f"\n[red bold]Error:[/red bold] {e!s}")
        raise typer.Exit(1) from e


@app.command()
def supported_formats():
    """Show information about supported file formats."""
    table = create_analysis_table("Supported File Formats")
    table.add_column("Format", style="cyan")
    table.add_column("Extensions", style="magenta")
    table.add_column("Description", style="green")

    formats = [
        ("FASTA", ".fa, .fasta", "Basic sequence format"),
        ("FASTQ", ".fq, .fastq", "Sequences with quality scores"),
        ("GenBank", ".gb, .gbk, .genbank", "Annotated sequence data"),
        ("EMBL", ".embl", "European sequence format"),
    ]

    for format_name, extensions, description in formats:
        table.add_row(format_name, extensions, description)

    console.print()
    console.print(table)


_TRANSLATE_EPILOG = """\b
Examples:

  tiny translate ATGAAATAG
      Translate an inline DNA sequence

  tiny translate --input CDKN1B_cds.fasta
      Translate from a FASTA/GenBank file

  tiny translate ATGAGA --table 2
      Use vertebrate mitochondrial genetic code

  tiny translate CTATTTCAT --strand -1
      Translate reverse complement

  tiny translate ATG --explain
      Print algorithm walk-through
"""


@app.command(name="translate", epilog=_TRANSLATE_EPILOG)
def translate_cmd(
    sequence: str = typer.Argument(None, help="DNA sequence (or use --input)."),
    input: Path | None = typer.Option(
        None, "--input", "-i", help="Path to a FASTA/GenBank/EMBL file."
    ),
    table: int = typer.Option(1, "--table", "-t", help="NCBI genetic code table number (1-33)."),
    frame: int = typer.Option(0, "--frame", "-f", help="Reading frame offset (0, 1, or 2)."),
    strand: int = typer.Option(
        1, "--strand", "-s", help="+1 for forward strand, -1 for reverse complement."
    ),
    to_stop: bool = typer.Option(
        False, "--to-stop", help="Halt translation at the first in-frame stop codon."
    ),
    explain: bool = typer.Option(False, "--explain", help="Print algorithm walk-through."),
):
    """Translate a DNA sequence to protein using the NCBI genetic code."""
    from tiny.algorithms.orf import translate
    from tiny.core.errors import InvalidSequenceError
    from tiny.core.sequence import DNASequence

    if explain:
        from tiny.algorithms.orf_explain import TRANSLATE_EXPLANATION

        console.print(
            Panel(TRANSLATE_EXPLANATION, title="How translate works", border_style="cyan")
        )

    if sequence is None and input is None:
        console.print("[red]Provide a sequence argument or --input file.[/red]")
        raise typer.Exit(code=2)

    if input is not None:
        from tiny.core.formats import FormatHandler

        records = FormatHandler.read_file(input)
        dna = records[0].sequence
    else:
        dna = sequence

    try:
        DNASequence(dna)
    except InvalidSequenceError as e:
        console.print(f"[red]Invalid sequence:[/red] {e}")
        raise typer.Exit(code=1) from e

    result = translate(dna, table_id=table, frame=frame, strand=strand, to_stop=to_stop)

    title = f"Protein (table {result.table_id})"
    if result.warnings:
        console.print()
        for w in result.warnings:
            console.print(f"[yellow]Warning:[/yellow] {w}")

    console.print(Panel(result.protein, title=title, border_style="green"))


_FIND_ORFS_EPILOG = """\b
Examples:

  tiny find-orfs --input CDKN1B_cds.fasta --min-length 100
      Find ORFs in a FASTA/GenBank file

  tiny find-orfs ATGAAATAG --min-length 0
      Force reporting of short ORFs (default 100 nt)

  tiny find-orfs ATGCCCTAA --min-length 0 --table 6
      Use ciliate nuclear genetic code (only TGA is stop)

  tiny find-orfs ATGAAATAG --min-length 0 --explain
      Print algorithm walk-through
"""


@app.command("find-orfs", epilog=_FIND_ORFS_EPILOG)
def find_orfs_cmd(
    sequence: str = typer.Argument(None, help="DNA sequence (or use --input)."),
    input: Path | None = typer.Option(
        None, "--input", "-i", help="Path to a FASTA/GenBank/EMBL file."
    ),
    table: int = typer.Option(1, "--table", "-t", help="NCBI genetic code table number."),
    min_length: int = typer.Option(
        100, "--min-length", "-m", help="Minimum ORF length in nucleotides."
    ),
    explain: bool = typer.Option(False, "--explain", help="Print algorithm walk-through."),
):
    """Find open reading frames in all six reading frames."""
    from tiny.algorithms.orf import find_orfs
    from tiny.core.errors import InvalidSequenceError
    from tiny.core.sequence import DNASequence

    if explain:
        from tiny.algorithms.orf_explain import FIND_ORFS_EXPLANATION

        console.print(
            Panel(FIND_ORFS_EXPLANATION, title="How find-orfs works", border_style="cyan")
        )

    if sequence is None and input is None:
        console.print("[red]Provide a sequence argument or --input file.[/red]")
        raise typer.Exit(code=2)

    if input is not None:
        from tiny.core.formats import FormatHandler

        records = FormatHandler.read_file(input)
        dna = records[0].sequence
    else:
        dna = sequence

    try:
        DNASequence(dna)
    except InvalidSequenceError as e:
        console.print(f"[red]Invalid sequence:[/red] {e}")
        raise typer.Exit(code=1) from e

    orfs = find_orfs(dna, table_id=table, min_length=min_length)
    if not orfs:
        console.print("[yellow]No ORFs found above min-length.[/yellow]")
        return

    tbl = create_analysis_table("Open Reading Frames")
    tbl.add_column("Frame")
    tbl.add_column("Strand")
    tbl.add_column("Start")
    tbl.add_column("End")
    tbl.add_column("Length (nt)")
    tbl.add_column("Protein")
    for orf in sorted(orfs, key=lambda o: (o.frame, o.start)):
        tbl.add_row(
            str(orf.frame),
            orf.strand,
            str(orf.start),
            str(orf.end),
            str(orf.length_nt),
            orf.protein if len(orf.protein) <= 60 else orf.protein[:57] + "...",
        )
    console.print(tbl)


_TM_EPILOG = """\b
Examples:

  tiny tm ATGCATGCATGCATGCATGC
      Owczarzy 2004 salt correction (default, matches IDT)

  tiny tm ATGCATGCATGCATGCATGC --salt santalucia
      SantaLucia 1998 entropy correction (matches BioPython)

  tiny tm ATGCATGCATGCATGCATGC --mg 3.0 --dntp 0.8
      PCR conditions with Mg2+ and dNTPs

  tiny tm ATGCATGCATGCATGCATGC --conc-dna 1.0 --conc-na 100
      Custom strand concentration and salt

  tiny tm --input primers.fasta
      Read sequence from a FASTA/GenBank file

  tiny tm ATGCATGC --explain
      Print algorithm walk-through with references
"""


@app.command(name="tm", epilog=_TM_EPILOG)
def tm_cmd(
    sequence: str = typer.Argument(None, help="DNA sequence (or use --input)."),
    input: Path | None = typer.Option(
        None, "--input", "-i", help="Path to a FASTA/GenBank/EMBL file."
    ),
    conc_dna: float = typer.Option(
        0.5, "--conc-dna", "-c", help="Strand concentration in μM (default 0.5)."
    ),
    conc_na: float = typer.Option(
        50.0, "--conc-na", "--na", help="Monovalent cation (Na⁺) in mM (default 50)."
    ),
    conc_mg: float = typer.Option(0.0, "--mg", help="Mg²⁺ concentration in mM."),
    conc_dntp: float = typer.Option(0.0, "--dntp", help="dNTP concentration in mM."),
    salt: str = typer.Option(
        "owczarzy", "--salt", help="Salt correction: 'owczarzy' (default) or 'santalucia'."
    ),
    explain: bool = typer.Option(False, "--explain", help="Print algorithm walk-through."),
):
    """Calculate primer melting temperature (nearest-neighbour model)."""
    from tiny.algorithms.primer_tm import SaltMethod, tm
    from tiny.core.errors import InvalidSequenceError
    from tiny.core.sequence import DNASequence

    if explain:
        from tiny.algorithms.primer_tm_explain import TM_EXPLANATION

        console.print(Panel(TM_EXPLANATION, title="How tm works", border_style="cyan"))

    if sequence is None and input is None:
        console.print("[red]Provide a sequence argument or --input file.[/red]")
        raise typer.Exit(code=2)

    if input is not None:
        from tiny.core.formats import FormatHandler

        records = FormatHandler.read_file(input)
        dna = records[0].sequence
    else:
        dna = sequence

    try:
        DNASequence(dna)
    except InvalidSequenceError as e:
        console.print(f"[red]Invalid sequence:[/red] {e}")
        raise typer.Exit(code=1) from e

    try:
        method = SaltMethod(salt)
    except ValueError:
        console.print(f"[red]Unknown salt method '{salt}'. Use 'owczarzy' or 'santalucia'.[/red]")
        raise typer.Exit(code=2) from None

    result = tm(
        dna,
        dna_conc=conc_dna,
        na_conc=conc_na,
        mg_conc=conc_mg,
        dntp_conc=conc_dntp,
        salt_method=method,
    )

    if result.warnings:
        for w in result.warnings:
            console.print(f"[yellow]Warning:[/yellow] {w}")

    # Build a Rich panel with the result
    lines = [
        f"[bold green]Tm = {result.tm} °C[/bold green]",
        f"Method: {result.salt_method}",
        f"GC content: {result.gc_content}%",
    ]
    if result.self_complementary:
        lines.append("[dim]Self-complementary (symmetry correction applied)[/dim]")
    lines.append(f"[dim]ΔH° = {result.dh} kcal/mol  |  ΔS° = {result.ds} cal/mol·K[/dim]")

    console.print(Panel("\n".join(lines), title="Melting Temperature", border_style="green"))


if __name__ == "__main__":
    app()
