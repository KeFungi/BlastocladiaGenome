import argparse
import csv

def parse_busco_to_gff3(busco_file, output_file):
    """
    Parses a BUSCO full_table.tsv file and converts it to GFF3 format.

    Args:
        busco_file (str): Path to the input BUSCO full_table.tsv file.
        output_file (str): Path to the output GFF3 file.
    """
    with open(busco_file, 'r') as infile, open(output_file, 'w') as outfile:
        outfile.write("##gff-version 3\n")
        
        reader = csv.reader(infile, delimiter='\t')
        for i, row in enumerate(reader):
            if not row or row[0].startswith('#'):
                continue

            if len(row) != 10:
                print(f"Skipping malformed row {i+1}: {row}")
                continue

            busco_id, status, sequence, gene_start, gene_end, strand, score, length, orthodb_url, description = row
            
            if status == 'Missing':
                continue

            attributes = f"ID={busco_id};Name={busco_id};status={status};orthodb_url={orthodb_url};description={description}"
            
            gff3_line = f"{sequence}\tBUSCO\tgene\t{gene_start}\t{gene_end}\t{score}\t{strand}\t.\t{attributes}\n"
            outfile.write(gff3_line)

def main():
    parser = argparse.ArgumentParser(description="Convert BUSCO full_table.tsv to GFF3 format.")
    parser.add_argument('--busco_file', required=True, help="Path to the BUSCO full_table.tsv file.")
    parser.add_argument('--output', required=True, help="Path to the output GFF3 file.")
    args = parser.parse_args()

    print(f"Parsing {args.busco_file}...")
    parse_busco_to_gff3(args.busco_file, args.output)
    print(f"GFF3 output written to {args.output}")

if __name__ == '__main__':
    main()
