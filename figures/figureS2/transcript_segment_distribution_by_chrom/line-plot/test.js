#!/usr/bin/env node

const fs = require('fs');
const path = require('path');
const { program } = require('commander');
const React = require('react');
const ReactDOMServer = require('react-dom/server');
const { LineChart, Line, XAxis, YAxis, CartesianGrid, Tooltip, Legend, ResponsiveContainer } = require('recharts');
const { JSDOM } = require('jsdom');
const svg2png = require('svg2png');

// Set up a DOM environment for React to use
const { window } = new JSDOM('<!DOCTYPE html><html><body></body></html>');
global.window = window;
global.document = window.document;
global.navigator = window.navigator;

// Define the program and its options
program
  .name('exon-plot')
  .description('CLI to generate exon distribution line plots using Recharts')
  .version('1.0.0')
  .option('-i, --input <file>', 'Input tab-delimited text file with exon data')
  .option('-o, --output <file>', 'Output file (svg or png)', 'exon-plot.svg')
  .option('-w, --width <pixels>', 'Width of the output image', '800')
  .option('-h, --height <pixels>', 'Height of the output image', '600')
  .option('-t, --title <text>', 'Chart title', 'Exon number distribution by segment groups')
  .parse();

const options = program.opts();

// Default data from the React component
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

// Function to create the chart component
function createChartComponent(data, chartOptions) {
  const width = parseInt(chartOptions.width);
  const height = parseInt(chartOptions.height);
  
  // Always include all lines
  const lines = [
    React.createElement(Line, {
      key: 'canonical',
      type: 'monotone',
      dataKey: 'canonical',
      name: 'Canonical segment',
      stroke: '#2E8B57',
      strokeWidth: 2,
      dot: { 
        fill: '#2E8B57', 
        r: 8, 
        stroke: 'white', 
        strokeWidth: 2 
      },
      activeDot: { 
        r: 12, 
        stroke: 'white', 
        strokeWidth: 2 
      }
    }),
    React.createElement(Line, {
      key: 'spliceVariant',
      type: 'monotone',
      dataKey: 'spliceVariant',
      name: 'Splice-variant segment',
      stroke: '#8B4513',
      strokeWidth: 2,
      dot: { 
        fill: '#8B4513', 
        r: 8, 
        stroke: 'white', 
        strokeWidth: 2 
      },
      activeDot: { 
        r: 12, 
        stroke: 'white', 
        strokeWidth: 2 
      }
    }),
    React.createElement(Line, {
      key: 'geneFusion',
      type: 'monotone',
      dataKey: 'geneFusion',
      name: 'Gene-fusion segment',
      stroke: '#663399',
      strokeWidth: 2,
      dot: { 
        fill: '#663399', 
        r: 8, 
        stroke: 'white', 
        strokeWidth: 2 
      },
      activeDot: { 
        r: 12, 
        stroke: 'white', 
        strokeWidth: 2 
      }
    }),
    React.createElement(Line, {
      key: 'neoSegment',
      type: 'monotone',
      dataKey: 'neoSegment',
      name: 'Neo-segment',
      stroke: '#FF69B4',
      strokeWidth: 2,
      dot: { 
        fill: '#FF69B4', 
        r: 8, 
        stroke: 'white', 
        strokeWidth: 2 
      },
      activeDot: { 
        r: 12, 
        stroke: 'white', 
        strokeWidth: 2 
      }
    })
  ];

  // Create the chart with all necessary components
  const chart = React.createElement(
    'div',
    { style: { width: width + 'px', height: height + 'px' } },
    React.createElement(
      'div',
      { style: { display: 'flex', flexDirection: 'column', alignItems: 'center', width: '100%' } },
      React.createElement(
        'h2',
        { style: { fontSize: '24px', fontWeight: 'bold', marginBottom: '16px' } },
        chartOptions.title
      ),
      React.createElement(
        'div',
        { style: { width: '100%', height: (height - 50) + 'px' } },
        React.createElement(
          LineChart,
          {
            width: width,
            height: height - 50,
            data: data,
            margin: { top: 20, right: 30, left: 20, bottom: 20 }
          },
          React.createElement(CartesianGrid, { strokeDasharray: '3 3' }),
          React.createElement(XAxis, { 
            dataKey: 'exon',
            label: { 
              value: 'Exon number', 
              position: 'insideBottomRight', 
              offset: -5,
              style: { fontSize: '16px', fontWeight: 'bold' }
            },
            tick: { fontSize: '14px', fontWeight: 'bold' }
          }),
          React.createElement(YAxis, {
            label: {
              value: 'Transcript segment number',
              angle: -90,
              position: 'insideLeft',
              style: { 
                textAnchor: 'middle', 
                fontSize: '16px',
                fontWeight: 'bold'
              }
            },
            tick: { fontSize: '14px', fontWeight: 'bold' }
          }),
          React.createElement(Tooltip, {
            contentStyle: { fontSize: '14px' }
          }),
          React.createElement(Legend, { 
            verticalAlign: 'bottom',
            align: 'center', 
            layout: 'horizontal',
            wrapperStyle: { 
              fontSize: '16px',
              padding: '20px 0 0 0',
              fontWeight: 'bold'
            },
            iconSize: 15,
            iconType: 'circle'
          }),
          ...lines
        )
      )
    )
  );

  return chart;
}

// Function to render chart to SVG and save as file
async function generateChart(data) {
  // Create the chart component
  const chart = createChartComponent(data, options);
  
  // Render the chart to an SVG string
  const svgString = ReactDOMServer.renderToString(chart);
  
  // Extract the SVG element from the rendered HTML
  const match = svgString.match(/<svg[^>]*>([\s\S]*?)<\/svg>/);
  
  if (!match) {
    console.error('Failed to extract SVG from rendered component');
    process.exit(1);
  }
  
  const extractedSvg = `<svg xmlns="http://www.w3.org/2000/svg" width="${options.width}" height="${options.height}">${match[1]}</svg>`;
  
  // Determine output format (SVG or PNG)
  const outputExt = path.extname(options.output).toLowerCase();
  
  if (outputExt === '.svg') {
    // Save as SVG
    fs.writeFileSync(options.output, extractedSvg);
    console.log(`SVG chart saved to ${options.output}`);
  } else if (outputExt === '.png') {
    // Convert SVG to PNG and save
    try {
      const pngBuffer = await svg2png(Buffer.from(extractedSvg));
      fs.writeFileSync(options.output, pngBuffer);
      console.log(`PNG chart saved to ${options.output}`);
    } catch (error) {
      console.error(`Error converting SVG to PNG: ${error.message}`);
      process.exit(1);
    }
  } else {
    console.warn(`Unknown output format: ${outputExt}. Saving as SVG.`);
    const svgOutputPath = options.output.replace(outputExt, '.svg');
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
      console.error(`Error reading input file: ${error.message}`);
      process.exit(1);
    }
  } else {
    console.log('Using default exon distribution data');
  }
  
  await generateChart(data);
}

main().catch(error => {
  console.error(`Error generating chart: ${error.message}`);
  process.exit(1);
});
