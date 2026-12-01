import {TRACE_BASES,type SangerTrace} from '../../models/sanger-analysis';

/** Integrate background-subtracted fluorescence between adjacent PLOC
 * midpoints, with the same piecewise-linear signal for each trace. */
export function cycleFluorescence(trace:SangerTrace,background:number[]){
 const areas:number[][]=[];
 const strength:number[]=[];
 const vectors:number[][]=[];
 for(const [cycle,peak] of trace.peaks.entries()){
  const left=cycle?trace.peaks[cycle-1]:peak-12;
  const right=cycle+1<trace.peaks.length?trace.peaks[cycle+1]:peak+12;
  const start=Math.max(0,(peak+left)/2);
  const end=Math.min(trace.channels.A.length-1,(peak+right)/2);
  const values=TRACE_BASES.map((base,index)=>{
   const channel=trace.channels[base];
   let area=0;
   for(let sample=Math.floor(start);sample<end;sample++){
    const lo=Math.max(start,sample),hi=Math.min(end,sample+1);
    const slope=channel[sample+1]-channel[sample];
    const from=channel[sample]+slope*(lo-sample)-background[index];
    const to=channel[sample]+slope*(hi-sample)-background[index];
    const width=hi-lo;
    if(from>=0&&to>=0)area+=(from+to)*width/2;
    else {
     // A crossing leaves a triangle over only the positive part of the segment.
     const positive=Math.max(from,to);
     if(positive>0)area+=positive*(positive/Math.abs(to-from))*width/2;
    }
   }
   return area;
  });
  const total=values.reduce((sum,value)=>sum+value,0);
  areas.push(values);
  strength.push(total);
  vectors.push(values.map(value=>total?value/total:0));
 }
 return{areas,strength,vectors};
}
