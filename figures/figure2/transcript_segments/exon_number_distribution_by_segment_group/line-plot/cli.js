#!/usr/bin/env node

const fs = require('fs');
const path = require('path');
const { program } = require('commander');
const React = require('react');
const ReactDOMServer = require('react-dom/server');
const { JSDOM } = require('jsdom');
const svg2png = require('svg2png');

// Import the chart component
const ExonDistributionChart = require('./app').default;

// Set up a DOM environment for React to use
const { window } = new JSDOM('<!DOCTYPE html><html><body></body></html>');
global.window = window;
global.document = window.document;
global.navigator = window.navigator;

// Default data
const defaultData = [
  { exon: '1', canonical: 150, spliceVariant: 650, geneFusion: 10, neoSegment: 20 },
  { exon: '2', canonical: 160, spliceVariant: 240, geneFusion: 15, neoSegment: 30 },
  { exon: '3', canonical: 70, spliceVariant: 160, geneFusion: 10, neoSegment: 25 },
  { exon: '4', canonical: 190, spliceVariant: 140, geneFusion: 15, neoSegment: 20 },
  { exon: '5', canonical: 170, spliceVariant: 100, geneFusion: 20, neoSegment: 30 },
  { exon: '6-10', canonical: 370, spliceVariant: 60, geneFusion: 25, neoSegment: 35 },
  { exon: '11-15', canonical: 300, spliceVariant: 40, geneFusion: 20, neoSegment: 30 },
  { exon: '16-20', canonical: 120, spliceVariant: 50, geneFusion: 15, neoSegment: 25 },
  { exon: '21-49', canonical: 110, spliceVariant: 60, geneFusion: 15, neoSegment: 20 },
];

// Define the program and its options
program
  .name('exon-plot')
  .description('CLI to generate exon distribution line plots')
  .version('1.0.0')
  .option('-i, --input <file>', 'Input tab-delimited text file with exon data')
  .option('-o, --output <file>', 'Output file (svg or png)', 'exon-plot.svg')
  .option('-w, --width <pixels>', 'Width of the output image', '800')
  .option('-h, --height <pixels>', 'Height of the output image', '500')
  .option('-t, --title <text>', 'Chart title', 'Exon number distribution by segment groups')
  .parse();

const options = program.opts();

// Function to render chart to SVG and save as file
async function generateChart(data, chartOptions) {
  // Create the chart component with the data
  const chartElement = React.createElement(ExonDistributionChart, { 
    data, 
    title: chartOptions.title 
  });
  
  // Render the chart to an SVG string
  const svgString = ReactDOMServer.renderToString(chartElement);
  
  // Extract the SVG element from the rendered HTML
  const match = svgString.match(/<svg[^>]*>([\s\S]*?)<\/svg>/);
  
  if (!match) {
    console.error('Failed to extract SVG from rendered component');
    process.exit(1);
  }
  
  const extractedSvg = `<svg xmlns="http://www.w3.org/2000/svg" width="${chartOptions.width}" height="${chartOptions.height}">${match[1]}</svg>`;
  
  // Determine output format (SVG or PNG)
  const outputExt = path.extname(chartOptions.output).toLowerCase();
  
  if (outputExt === '.svg') {
    // Save as SVG
    fs.writeFileSync(chartOptions.output, extractedSvg);
    console.log(`SVG chart saved to ${chartOptions.output}`);
  } else if (outputExt === '.png') {
    // Convert SVG to PNG and save
    try {
      const pngBuffer = await svg2png(Buffer.from(extractedSvg));
      fs.writeFileSync(chartOptions.output, pngBuffer);
      console.log(`PNG chart saved to ${chartOptions.output}`);
    } catch (error) {
      console.error(`Error converting SVG to PNG: ${error.message}`);
      process.exit(1);
    }
  } else {
    console.warn(`Unknown output format: ${outputExt}. Saving as SVG.`);
    const svgOutputPath = chartOptions.output.replace(outputExt, '.svg');
    fs.writeFileSync(svgOutputPath, extractedSvg);
    console.log(`SVG chart saved to ${svgOutputPath}`);
  }
}

// Main execution
async function main() {
  let data = defaultData;
  
  // If input file is provided, read from it
  if (options.input) {
    try {
      const inputContent = fs.readFileSync(options.input, 'utf8');
      
      // Parse tab-delimited file
      const lines = inputContent.trim().split('\n');
      const headers = lines[0].split('\t');
      
      data = lines.slice(1).map(line => {
        const values = line.split('\t');
        const dataPoint = {};
        
        headers.forEach((header, index) => {
          dataPoint[header] = header === 'exon' ? values[index] : parseInt(values[index]);
        });
        
        return dataPoint;
      });
      
      console.log(`Loaded data from ${options.input}`);
    } catch (error) {
      // If the input file is not found, check if it's the default data file
      if (error.code === 'ENOENT' && path.basename(options.input) === 'default_exon_data.tsv') {
        try {
          // Try to find the default data file in the installation directory
          const defaultDataPath = path.join(path.dirname(process.argv[1]), 'default_exon_data.tsv');
          const inputContent = fs.readFileSync(defaultDataPath, 'utf8');
          
          // Parse tab-delimited file
          const lines = inputContent.trim().split('\n');
          const headers = lines[0].split('\t');
          
          data = lines.slice(1).map(line => {
            const values = line.split('\t');
            const dataPoint = {};
            
            headers.forEach((header, index) => {
              dataPoint[header] = header === 'exon' ? values[index] : parseInt(values[index]);
            });
            
            return dataPoint;
          });
          
          console.log(`Loaded default data from ${defaultDataPath}`);
        } catch (defaultDataError) {
          console.error(`Error reading input file: ${error.message}`);
          process.exit(1);
        }
      } else {
        console.error(`Error reading input file: ${error.message}`);
        process.exit(1);
      }
    }
  } else {
    console.log('Using default exon distribution data');
  }
  
  await generateChart(data, options);
}

main().catch(error => {
  console.error(`Error generating chart: ${error.message}`);
  process.exit(1);
}); 
