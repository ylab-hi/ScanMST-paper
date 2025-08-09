import React from 'react';
import { LineChart, Line, XAxis, YAxis, CartesianGrid, Tooltip, Legend, ResponsiveContainer } from 'recharts';

// Default data extracted from the image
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

const ExonDistributionChart = ({ 
  data = defaultData, 
  title = 'Exon number distribution by segment groups' 
}) => {
  return (
    <div className="w-full h-full">
      <div className="flex flex-col items-center w-full">
        <h2 className="text-xl font-bold mb-4">{title}</h2>
        <div className="w-full h-96">
          <ResponsiveContainer width="100%" height="100%">
            <LineChart
              data={data}
              margin={{
                top: 5,
                right: 30,
                left: 20,
                bottom: 5,
              }}
            >
              <CartesianGrid strokeDasharray="3 3" />
              <XAxis dataKey="exon" label={{ value: 'Exon number', position: 'insideBottomRight', offset: -10 }} />
              <YAxis
                label={{
                  value: 'Transcript segment number',
                  angle: -90,
                  position: 'insideLeft',
                  style: { textAnchor: 'middle' }
                }}
              />
              <Tooltip />
              <Legend verticalAlign="top" height={36} />
              <Line
                type="monotone"
                dataKey="canonical"
                name="Canonical segment"
                stroke="#2E8B57"
                strokeWidth={2}
                dot={{ 
                  fill: '#2E8B57', 
                  r: 5, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
                activeDot={{ 
                  r: 8, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
              />
              <Line
                type="monotone"
                dataKey="spliceVariant"
                name="Splice-variant segment"
                stroke="#8B4513"
                strokeWidth={2}
                dot={{ 
                  fill: '#8B4513', 
                  r: 5, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
                activeDot={{ 
                  r: 8, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
              />
              <Line
                type="monotone"
                dataKey="geneFusion"
                name="Gene-fusion segment"
                stroke="#663399"
                strokeWidth={2}
                dot={{ 
                  fill: '#663399', 
                  r: 5, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
                activeDot={{ 
                  r: 8, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
              />
              <Line
                type="monotone"
                dataKey="neoSegment"
                name="Neo-segment"
                stroke="#FF69B4"
                strokeWidth={2}
                dot={{ 
                  fill: '#FF69B4', 
                  r: 5, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
                activeDot={{ 
                  r: 8, 
                  stroke: 'white', 
                  strokeWidth: 2 
                }}
              />
            </LineChart>
          </ResponsiveContainer>
        </div>
      </div>
    </div>
  );
};

export default ExonDistributionChart;