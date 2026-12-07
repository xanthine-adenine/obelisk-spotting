"""Produce a copy of an input .fasta with the ends of the sequences padded in a circular manner."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import SeqIO


def padded_records(records, padding):
    for record in records:
        if padding:
            if not record.seq:
                raise ValueError(f"Cannot pad empty FASTA record {record.id!r}")
            repeats, remainder = divmod(padding, len(record.seq))
            record.seq += record.seq * repeats + record.seq[:remainder]
        yield record


def main():
    parser = argparse.ArgumentParser(
        description="Append bases from the start of each FASTA record for circular alignment."
    )
    parser.add_argument("input_fasta", type=Path, help="Input FASTA file")
    parser.add_argument(
        "-p",
        "--padding",
        type=int,
        required=True,
        help="Number of bases to append to each record (zero or more)",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help="Output FASTA path (default: <input_stem>_circ_padded.fasta beside the input)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="Directory for the default filename or a relative --output path",
    )
    args = parser.parse_args()
    if args.padding < 0:
        parser.error("--padding must be zero or greater")

    filename = f"{args.input_fasta.stem}_circ_padded.fasta"
    if args.output_dir is not None:
        output = args.output_dir / (args.output or filename)
    else:
        output = args.output or args.input_fasta.with_name(filename)

    try:
        if output.resolve() == args.input_fasta.resolve():
            parser.error("Input and output must be different files")
        with args.input_fasta.open() as source:
            output.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=output.parent) as temp_dir:
                staged = Path(temp_dir) / "padded.fasta"
                records = SeqIO.parse(source, "fasta")
                count = SeqIO.write(
                    padded_records(records, args.padding), staged, "fasta"
                )
                if not count:
                    raise ValueError("Input contains no FASTA records")
                staged.replace(output)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
