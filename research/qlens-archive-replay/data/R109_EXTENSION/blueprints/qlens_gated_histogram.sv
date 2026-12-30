// R109 logical RTL blueprint; NOT synthesized or timing-closed.
// One accepted 60-ns gate per strobe, start coincident with first gate.
// Exactly G valid strobes per frame; phase 0..59 ns on asserted channels.
module qlens_gated_histogram #(
 parameter integer G=555555
)(input logic clk, rst, gate_strobe, frame_start,
  input logic [7:0] hit,
  input logic [5:0] phase [0:7],
  output logic frame_done, protocol_error,
  output logic [20:0] hist_snapshot [0:27][0:63],
  output logic [19:0] singles_snapshot [0:7]);
 logic [19:0] gate_index;
 logic active;
 logic old_valid [0:7][1:64];
 logic [5:0] old_phase [0:7][1:64];
 logic [20:0] hist [0:27][0:63];
 logic [19:0] singles [0:7];
 logic ge [0:27][0:64], lt [0:27][0:64];
 logic [1:0] increment [0:27][0:63];
 logic valid_phases;
 integer pairidx;
 always_comb begin
  valid_phases=1'b1;
  for(int c=0;c<8;c++)if(hit[c] && phase[c]>=60)valid_phases=1'b0;
  pairidx=0;
  for(int i=0;i<8;i++)begin
   for(int j=i+1;j<8;j++)begin
    ge[pairidx][0]=hit[i]&&hit[j]&&(phase[j]>=phase[i]);
    lt[pairidx][0]=hit[i]&&hit[j]&&(phase[j]<phase[i]);
    for(int d=1;d<=64;d++)begin
     ge[pairidx][d]=!frame_start&&old_valid[i][d]&&hit[j]&&(phase[j]>=old_phase[i][d]);
     lt[pairidx][d]=!frame_start&&old_valid[i][d]&&hit[j]&&(phase[j]<old_phase[i][d]);
    end
    for(int b=0;b<64;b++)increment[pairidx][b]={1'b0,ge[pairidx][b]}+{1'b0,lt[pairidx][b+1]};
    pairidx=pairidx+1;
   end
  end
 end
 always_ff @(posedge clk)begin
  if(rst)begin
   frame_done<=0;protocol_error<=0;gate_index<=0;active<=0;
   for(int i=0;i<8;i++)begin
    singles[i]<=0;singles_snapshot[i]<=0;
    for(int d=1;d<=64;d++)begin old_valid[i][d]<=0;old_phase[i][d]<=0;end
   end
   for(int p=0;p<28;p++)for(int b=0;b<64;b++)begin hist[p][b]<=0;hist_snapshot[p][b]<=0;end
  end else begin
   frame_done<=0;
   if(gate_strobe)begin
    if(!valid_phases || (frame_start&&active) || (!frame_start&&!active))protocol_error<=1;
    else begin
     for(int i=0;i<8;i++)begin
      for(int d=64;d>=2;d--)begin old_valid[i][d]<=frame_start?1'b0:old_valid[i][d-1];old_phase[i][d]<=old_phase[i][d-1];end
      old_valid[i][1]<=hit[i];old_phase[i][1]<=phase[i];
      singles[i]<=(frame_start?20'd0:singles[i])+{19'd0,hit[i]};
      if((frame_start&&G==1)||(!frame_start&&gate_index==G-1))singles_snapshot[i]<=(frame_start?20'd0:singles[i])+{19'd0,hit[i]};
     end
     for(int p=0;p<28;p++)for(int b=0;b<64;b++)begin
      hist[p][b]<=(frame_start?21'd0:hist[p][b])+{19'd0,increment[p][b]};
      if((frame_start&&G==1)||(!frame_start&&gate_index==G-1))hist_snapshot[p][b]<=(frame_start?21'd0:hist[p][b])+{19'd0,increment[p][b]};
     end
     if((frame_start&&G==1)||(!frame_start&&gate_index==G-1))begin frame_done<=1;active<=0;gate_index<=0;end
     else begin active<=1;gate_index<=frame_start?20'd1:gate_index+1'b1;end
    end
   end
  end
 end
endmodule
