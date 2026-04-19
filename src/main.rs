use rayon::vec;

use crate::HeatEquation::{CrankNikolson, EilerSheme};

mod matrix;
mod HeatEquation;
mod visials;


fn main() {
    let dx = 1.0;
    let nx = 100;
    let total_time = 10000.0;
    let dt = 1.0;
    let a = 0.5;
    let h = 1.5;
    let temp_ext = 100.0;
    let border_condition: usize = 1;

    let sources = vec![0.0; nx];

    let mut initial = vec![50.0; nx];
    initial[0] = 0.0;
    initial[nx-1] = 0.0;

    let mut eiler = EilerSheme::new(dx, dt, a, initial, total_time, temp_ext, h, sources, border_condition);
    // Eiler.resolve();

    let mut filename = "Heat.html";
    let limits = vec![0.0, 50.0];
    visials::plot_wireframe(&eiler.matrix, &eiler.dx, &eiler.dt, Some(filename), limits);
    let nt = eiler.matrix.n_rows;
    println!("0:0 - {:.5}", eiler.matrix[(0,0)]);
    println!("0:-1 - {:.5}", eiler.matrix[(0,nx-1)]);
    println!("-1:0 - {:.5}", eiler.matrix[(nt-1,nx-1)]);
    println!("-1:-1 - {:.5}", eiler.matrix[(nt-1,nx-1)]);
    println!("100:0 - {:.5}", eiler.matrix[(100,nx-1)]);
    println!("1000:-1 - {:.5}", eiler.matrix[(100,nx-1)]);
    println!("CrankNikolson");

    filename = "Heat2new.html";
    let mut initial = vec![50.0;nx];
    initial[0] = 0.0;
    initial[nx-1] = 0.0;
    let sources = vec![0.0;nx];
    let limits = vec![0.0, 50.0];
    let mut syst = CrankNikolson::new(dx, dt, a, initial, total_time, sources);
    syst.resolve();
    visials::plot_wireframe(&syst.matrix, &syst.dx, &syst.dt, Some(filename), limits);


}
