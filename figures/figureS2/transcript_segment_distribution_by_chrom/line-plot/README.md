# Exon Plot CLI

A command-line tool to generate exon distribution line plots using React and Recharts.

## Installation

```bash
npm install -g .
```

## Usage

### Basic Usage (Default Data)

```bash
exon-plot -i default_exon_data.tsv
```

This will generate an SVG plot using the default exon distribution data.

### Custom Input File

Create a tab-delimited text file (e.g., `exon_data.tsv`) with the following format:

```
exon	canonical	spliceVariant	geneFusion	neoSegment
1	150	650	10	20
2	160	240	15	30
3	70	160	10	25
```

Then generate a plot:

```bash
exon-plot -i exon_data.tsv -o my_exon_plot.svg
```

### Options

- `-i, --input <file>`: Input tab-delimited text file with exon data
- `-o, --output <file>`: Output file (svg or png), default is `exon-plot.svg`
- `-w, --width <pixels>`: Width of the output image, default is 800
- `-h, --height <pixels>`: Height of the output image, default is 600
- `-t, --title <text>`: Chart title, default is "Exon number distribution by segment groups"

## Example

```bash
# Generate a PNG with a custom title
exon-plot -i data.tsv -o plot.png -t "My Custom Exon Distribution"
```

## Requirements

- Node.js (v14 or later)
- npm

## License

ISC 