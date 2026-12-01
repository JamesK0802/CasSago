/** Worker requests contain the same compiled CSC model and objective units
 * that the serial QDLDL call uses. Returned vectors are only proposals. */
export interface ConicBatchModel {
 pStarts:Uint32Array;pIndices:Uint32Array;pValues:Float64Array;
 starts:Uint32Array;indices:Uint32Array;values:Float64Array;b:Float64Array;
 n:number;rowCount:number;cones:string;
}
export type ConicBatch = (
 model:ConicBatchModel, costs:Float64Array[], settings:string
)=>Promise<unknown[]>;
