import argparse
import gzip
import os
import pandas as pd

from g4DiscoveryFuncs import *

if __name__ == "__main__":
    
    parser = argparse.ArgumentParser()
    parser.add_argument("-fa", "--fasta_file", type=str, required=True, 
                        help="Path to the input FASTA file")
    parser.add_argument("-o", "--output", type=str, required=True, 
                        help="Path to the gzipped output BED file")
    parser.add_argument("-t", "--tetrad", type=int, default=3, required=False,
                        help="Minimum number of tetrads for a G4 to be considered")
    parser.add_argument("-ps", "--pqsscore", type=int, default=40, required=False,
                        help="Minimum pqsfinder score for a G4 to be considered")
    parser.add_argument("-hs", "--g4hunter", type=float, default=1.5, required=False,
                        help="Minimum absolute G4Hunter score for a G4 to be considered")
    parser.add_argument("-psd", "--rscript_min_pqsscore", type=str, required=False, default=30,
                        help="Minimum pqsfinder score for the pqsfinder rscript to run")
    parser.add_argument("-m", "--multi", action="store_true", help="Flag to indicate if the input FASTA file contains multiple records")
    args = parser.parse_args()

    if not args.output.endswith(".gz"):
        args.output += ".gz"

    input_file_path = args.fasta_file
    output_file_path = os.path.dirname(args.output)
    output_file_name = os.path.basename(args.fasta_file) + ".pqs"

    # Automatically detect extension, open gzipped or uncompressed FASTA file accordingly
    opener = gzip.open if input_file_path.endswith(".gz") else open
    mode = "rt" if input_file_path.endswith(".gz") else "r"
    with opener(input_file_path, mode) as handle:
        pansn = [str(record.id) for record in SeqIO.parse(handle, "fasta")]
        if len(pansn) > 1 and not args.multi:
            raise ValueError("Multiple records detected in the FASTA file. Please use the -m flag to indicate that the input contains multiple records.")

    print(f"[g4Discovery] Input: {input_file_path} ({len(pansn)} sequence(s))")
    print(f"[g4Discovery] Parameters: tetrad={args.tetrad}, pqsscore={args.pqsscore}, g4hunter={args.g4hunter}, rscript_min_score={args.rscript_min_pqsscore}")

    rscript = "run_pqsfinder_multi.R" if args.multi else "run_pqsfinder.R"
    print(f"[g4Discovery] Running Rscript: {rscript}")
    if run_rscript(input_file_path, output_file_path, output_file_name, pqs_min_score=args.rscript_min_pqsscore, is_multi=args.multi) == 0:

        # Filter G4s
        pqs_fasta_file = os.path.join(output_file_path, output_file_name)
        if not os.path.exists(pqs_fasta_file):
            print("[g4Discovery] No PQS candidates produced by pqsfinder; writing empty output.")
            open(args.output, "w").close()
        else:
            print("[g4Discovery] Filtering G4s...")
            filteredG4s = filterG4s(fasta_file=pqs_fasta_file, min_tetrad=args.tetrad, min_score=args.pqsscore, min_g4hunterscore=args.g4hunter)
            print(f"[g4Discovery] {len(filteredG4s)} G4(s) passed score/tetrad/motif filters")

            # Filter the DataFrames
            plus_strand_df  = filterNonOverlappingG4sCmplx(filteredG4s[filteredG4s["strand"] == "+"])
            #minus_strand_df = filterNonOverlappingG4sCmplx(filteredG4s[filteredG4s["strand"] == "-"])
            minus_strand_df = pd.DataFrame()  # Keep empty DF for legacy support
            print(f"[g4Discovery] Non-overlapping G4s: {len(plus_strand_df)} (+), {len(minus_strand_df)} (-)")

            # Write the output to a file if there are G4s found on either strand
            if plus_strand_df.empty and minus_strand_df.empty:
                print("[g4Discovery] No G4s remaining after overlap filtering; writing empty output.")
                open(args.output, "w").close()
            else:
                final = pd.concat([df for df in [plus_strand_df, minus_strand_df] if not df.empty], axis=0)
                final.sort_values(by=["start","end"], ascending=[True,False], inplace=True)
                final.to_csv(args.output, sep="\t", header=False, index=False, compression="gzip")
                print(f"[g4Discovery] Wrote {len(final)} G4(s) to {args.output}")

            # Remove the .pqs generated file to save space
            os.remove(f"{os.path.abspath(output_file_path)}/{output_file_name}")
            print("[g4Discovery] Cleaned up intermediate .pqs file")
    else:
        print("[g4Discovery] Pqsfinder run failed")
