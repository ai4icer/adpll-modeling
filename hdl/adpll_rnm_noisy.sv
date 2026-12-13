// ADPLL real-number equivalent model (discrete-time, ref-cycle step)
// Spec (Day1 defaults): fref=40MHz, fout=3.6GHz (N=90), TDC 1ps, DCO step 10kHz
// Loop: TDC quantizes phase error -> PI digital loop filter -> DCO freq control
// Equivalent of adpll_va.va for local open-source simulation (iverilog/verilator).
`timescale 1ns/1ps
module adpll_rnm_noisy;
  parameter real FREF   = 40.0e6;
  parameter real FTGT   = 3.6e9;
  parameter real N_DIV  = 90.0;
  parameter real TDC_LSB_PS = 1.0;      // ps
  parameter real KDCO   = 10.0e3;       // Hz per DCO code (freq step)
  parameter real F0     = 3.59e9;       // DCO free-running at code=0 (10MHz low, within pull-in)
  // PI loop filter gains (per ref cycle), tuned for ~1MHz BW prior (Day3)
  parameter real KP = 3.2;            // code per TDC LSB
  parameter real KI = 0.35;             // code per TDC LSB per cycle (integral)
  parameter int  CYCLES = 200000;       // 5 ms
  parameter real DCO_SIGMA_PS = 0.15;   // DCO phase increment noise per ref cycle (ps rms)
  parameter real REF_SIGMA_PS = 0.05;   // reference jitter per cycle (ps rms)

  real phase_err_ps;    // ref phase - fb phase, in ps at ref rate
  real fb_phase;        // accumulated DCO phase (cycles)
  real integ;           // integral path state (codes)
  real code;            // DCO control code
  real fout;
  integer tdc_code;
  integer i;
  integer fd;
  real lock_err_sum; integer lock_cnt;
  real err_hist [0:1999];

  function real gauss;
    real u1, u2;
    begin
      u1 = ($random % 1000000) / 1000000.0; if (u1 < 0) u1 = -u1; if (u1 == 0.0) u1 = 1e-6;
      u2 = ($random % 1000000) / 1000000.0; if (u2 < 0) u2 = -u2;
      gauss = $sqrt(-2.0 * $ln(u1)) * $cos(6.283185307 * u2);
    end
  endfunction

  initial begin
    fd = $fopen("adpll_rnm_noisy.csv", "w");
    $fwrite(fd, "cycle,phase_err_ps,tdc_code,code,fout_ghz\n");
    fb_phase = 0.0; integ = 0.0; code = 0.0; fout = F0;
    lock_err_sum = 0.0; lock_cnt = 0;
    for (i = 0; i < CYCLES; i = i + 1) begin
      // phase error at ref edge: fractional fb cycles vs integer N cycles
      phase_err_ps = (i * N_DIV - fb_phase) / FTGT * 1.0e12 + gauss() * REF_SIGMA_PS;
      // TDC range: wrap to +- half ref period (12500 ps)
      while (phase_err_ps > 12500.0) phase_err_ps = phase_err_ps - 25000.0;
      while (phase_err_ps < -12500.0) phase_err_ps = phase_err_ps + 25000.0;
      // TDC quantization (1ps LSB, round)
      tdc_code = $rtoi(phase_err_ps / TDC_LSB_PS + (phase_err_ps >= 0 ? 0.5 : -0.5));
      // PI loop filter
      integ = integ + KI * tdc_code;
      code  = KP * tdc_code + integ;
      if (code < 0.0) code = 0.0;
      if (code > 20000.0) code = 20000.0;
      // DCO: freq from quantized code (10kHz step)
      fout = F0 + KDCO * $rtoi(code + 0.5);
      // advance DCO phase over one ref period
      fb_phase = fb_phase + fout / FREF + gauss() * DCO_SIGMA_PS / 277.778; // ps -> fb cycles (1 cyc=277.8ps)
      if (1)
        $fwrite(fd, "%0d,%f,%0d,%f,%f\n", i, phase_err_ps, tdc_code, code, fout/1.0e9);
      if (i >= CYCLES-2000) begin
        err_hist[i-(CYCLES-2000)] = phase_err_ps;
        lock_err_sum = lock_err_sum + phase_err_ps;
        lock_cnt = lock_cnt + 1;
      end
    end
    $fclose(fd);
    $display("final fout = %f GHz, code = %f", fout/1.0e9, code);
    $display("mean phase err (last 2000 cycles) = %f ps", lock_err_sum/lock_cnt);
    $finish;
  end
endmodule
