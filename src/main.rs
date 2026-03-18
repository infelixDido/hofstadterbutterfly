fn nth_farey_sequence(n: u32) -> Vec<(u32, u32)> {
    let mut a: u32 = 0;
    let mut b: u32 = 1;
    let mut c: u32 = 1;
    let mut d: u32 = n;
    let mut rational_sequence: Vec<(u32, u32)> = vec![];
    rational_sequence.push((a, b));
    while c <= n {
        let k = (n + b) / d;
        (a, b, c, d) = (c, d, k * c - a, k * d - b);
        rational_sequence.push((a, b));
    }
    rational_sequence
}

fn harper_eigenvalues(numerator: u32, denominator: u32) -> Vec<f64> {
    let size = denominator as usize;
    let reduced_flux = numerator as f64 / denominator as f64;
    let mut hamiltonian = nalgebra::DMatrix::<f64>::from_element(size, size, 0.0);

    for site in 0..size {
        let next_site = (site + 1) % size;
        
        // on-site energy from magnetic phase at this lattice site
        hamiltonian[(site, site)] = 2.0 * (2.0 * std::f64::consts::PI * reduced_flux * site as f64).cos();
        
        // hopping terms connecting adjacent sites
        hamiltonian[(site, next_site)] = 1.0;
        hamiltonian[(next_site, site)] = 1.0;
    }

    let eigen = hamiltonian.symmetric_eigen();
    eigen.eigenvalues.iter().copied().collect()
}

fn main() {
    let width: u32 = 2000;
    let height: u32 = 2000;
    let farey_depth: u32 = 300;

    let energy_min: f64 = -4.0;
    let energy_max: f64 = 4.0;

    let mut image = image::ImageBuffer::from_pixel(width, height, image::Rgb([255u8, 255u8, 255u8]));

    let farey = nth_farey_sequence(farey_depth);

    for (p, q) in farey {
        let reduced_flux = p as f64 / q as f64;
        let eigenvalues = harper_eigenvalues(p, q);

        let px = (reduced_flux * (width - 1) as f64) as u32;

        for e in eigenvalues {
            let normalized = (e - energy_min) / (energy_max - energy_min);
            let py = ((1.0 - normalized) * (height - 1) as f64) as u32;

            if px < width && py < height {
                let hue = (q as f64 / farey_depth as f64 * 255.0) as u8;
                image.put_pixel(px, py, image::Rgb([hue, 0u8, 255u8 - hue]));
            }
        }
    }

    image.save("butterfly.png").expect("failed to save image");
    println!("saved butterfly.png");
}
