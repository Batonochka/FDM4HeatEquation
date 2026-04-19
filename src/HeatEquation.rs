use rayon::{iter::{IndexedParallelIterator, IntoParallelRefMutIterator, ParallelIterator}, vec};

use crate::matrix::{Matrix};

pub struct EilerSheme {
    pub matrix : Matrix,
    pub dx: f64,
    pub dt: f64,
    a: f64,
    temp_ext: f64,
    h: f64,
    sources: Vec<f64>,
    border_condition: usize,
    // принимает 3 значение: "1" - фиксированная температура, "2" - нет теплообмена, "3" теплообмен по ньютону
}

impl EilerSheme {
    pub fn new(dx: f64, dt: f64, a: f64, initial: Vec<f64>, total_time: f64,
    temp_ext: f64, h: f64, sources: Vec<f64>, border_condition: usize) -> Self
    {
        let nx = initial.len();
        let nt = (total_time / dt).ceil() as usize;
        let mut matrix = Matrix::new(nt, nx);
        if nx != sources.len() {
            panic!("не сходятся размеры")
        }
        for j in 0..nx {
            matrix[(0,j)] = initial[j];
        }
        Self {matrix,
            dx,
            dt,
            a,
            temp_ext,
            h,
            sources,
            border_condition
        }
    }
    pub fn stability (&self) -> f64 {
        let stability = self.a * self.a * self.dt / (self.dx * self.dx);
        if stability > 0.5 {
            eprintln!("Нарушено условие сходимости: альфа = {:.3}", stability);
        }
        stability
    }
    pub fn resolve(&mut self) {
        let alpha = self.stability();
        let nt = self.matrix.n_rows;
        let nx = self.matrix.n_cols;
        for i in 1..nt {
            let mut current = vec![0.0; nx];
            current.par_iter_mut().enumerate().for_each(|(j,elem)| {
                if j != 0 && j != nx-1 { 
                    *elem = self.matrix[(i-1,j)] + alpha * (
                        self.matrix[(i-1,j+1)] + self.matrix[(i-1,j-1)] - 
                        2.0 * self.matrix[(i-1,j)]) + self.sources[j];
                } else {
                    match self.border_condition {
                        1 => {*elem = self.matrix[(i,j)]},
                        2 => {
                            if j == 0 {*elem = self.matrix[(i-1,j)] + 2.0 * alpha *
                            (self.matrix[(i-1,j+1)] - self.matrix[(i-1,j)])}
                            else {*elem = self.matrix[(i,j)] + 2.0 * alpha *
                            (self.matrix[(i-1,j-1)] - self.matrix[(i-1,j)])}
                        },
                        3 => {if j == 0 {
                            *elem = self.matrix[(i-1,j)] + 2.0 * alpha * (
                                (self.matrix[(i-1,j+1)]-self.matrix[(i-1,j)]) +
                                self.dx * self.h * (self.matrix[(i-1,j)] - self.temp_ext)
                            )
                        } else {
                            *elem = self.matrix[(i-1,j)] + 2.0 * alpha * (
                                (self.matrix[(i-1,j-1)]-self.matrix[(i-1,j)]) +
                                self.dx * self.h * (self.matrix[(i-1,j)] - self.temp_ext)
                            )
                        }},
                        _ => panic!("Wrong border condition!")
                    }
                    // тут надо будет реализовать несколько г.у. (теплообмен и изоляцию)
                    // сейчас только поддержание под определенной температурой
                    *elem = self.matrix[(i,j)]
                }
            });
            for j in 0..nx {
                self.matrix[(i,j)] = current[j];
            }
        }
    }
}

pub struct CrankNikolson {
    pub matrix: Matrix,
    pub dx: f64,
    pub dt: f64,
    a: f64,
    sources: Vec<f64>,
}

impl CrankNikolson {
    pub fn new(dx: f64, dt: f64, a: f64, initial: Vec<f64>, total_time: f64, sources: Vec<f64>) -> Self {
        let nt = (total_time / dt).ceil() as usize;
        let nx = initial.len();
        let mut matrix = Matrix::new(nt, nx);
        for i in 0..nx {
            matrix[(0,i)] = initial[i];
        }
        CrankNikolson { matrix, dx, dt, a, sources }
    }
    pub fn resolve(&mut self) {
        let nx = self.matrix.n_cols;
        let nt = self.matrix.n_rows;
        let g = self.a * self.a * self.dt / (self.dx * self.dx);

        let left_val = self.matrix[(0,0)];
        let right_val = self.matrix[(0,nx-1)];

        let mut a_coeff = vec![0.0; nx];
        let mut b_coeff = vec![0.0; nx];
        let mut c_coeff = vec![0.0; nx];
        let mut d_rhs = vec![0.0; nx];

        a_coeff[0] = 0.0;
        b_coeff[0] = 1.0;
        c_coeff[0] = 0.0;
        d_rhs[0] = left_val;

        a_coeff[nx-1] = 0.0;
        b_coeff[nx-1] = 1.0;
        c_coeff[nx-1] = 0.0;
        d_rhs[nx-1] = right_val;
        for i in 1..nt {
            for j in 1..nx-1 {
                a_coeff[j] = -g / 2.0;
                b_coeff[j] = 1.0 + g;
                c_coeff[j] = -g / 2.0;
                let u = self.matrix[(i-1,j)];
                let u_r = self.matrix[(i-1,j+1)];
                let u_l = self.matrix[(i-1,j-1)];
                d_rhs[j] = (g / 2.0) * u_l + (1.0 - g) * u + (g / 2.0) * u_r;
            }
            let x = Self::thomas(&a_coeff, &b_coeff, &c_coeff, &d_rhs);
            for j in 0..nx {
                self.matrix[(i,j)] = x[j];
            }
        }
        for j in 1..nx-1 {
            a_coeff[j] = -g / 2.0;
            b_coeff[j] = 1.0 + g;
            c_coeff[j] = -g / 2.0;
        }


    }
    fn thomas(a: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> Vec<f64> {
        let n = a.len();
        let mut cp = vec![0.0; n];
        let mut dp = vec![0.0; n];
        let mut x = vec![0.0; n];

        cp[0] = c[0] / b[0];
        dp[0] = d[0] / b[0];
        for i in 1..n {
            let denom = b[i] - a[i] * cp[i-1];
            cp[i] = c[i] / denom;
            dp[i] = (d[i] - a[i] * dp[i-1]) / denom;
        }
        x[n-1] = dp[n-1];
        for i in (0..n-1).rev() {
            x[i] = dp[i] - cp[i] * x[i+1];
        }
        return x;
    }
}