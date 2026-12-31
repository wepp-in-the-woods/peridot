use peridot::netw::read_netw_tab;
use peridot::raster::Raster;
use peridot::watershed_abstraction::walk_channels;

#[test]
fn channel_134_follows_the_bends_through_tied_elevations() {
    let root = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/watershed_abstraction/mdobre-scarce-belch/dem/topaz/"
    );
    let grid = Raster::<i32>::read(&format!("{root}SUBWTA.ARC")).unwrap();
    let flow = Raster::<u8>::read(&format!("{root}FLOVEC.ARC")).unwrap();
    let dem = Raster::<f32>::read(&format!("{root}RELIEF.ARC")).unwrap();
    let slope = Raster::<f32>::read(&format!("{root}FVSLOP.ARC")).unwrap();
    let aspect = Raster::<f32>::read(&format!("{root}TASPEC.ARC")).unwrap();
    let (network, _) = read_netw_tab(&format!("{root}NETW.TAB"), &grid).unwrap();
    let mut indices = grid.indices_map();
    for _ in 0..2 {
        let channels = walk_channels(
            &grid, &indices, &dem, &flow, &slope, &aspect, &network, false,
        );
        let channel = channels
            .flowpaths
            .iter()
            .find(|f| f.topaz_id == 134)
            .unwrap();
        // FLOVEC on the 274-column grid. Four diagonal and 15 axial steps.
        assert_eq!(
            channel.indices,
            [
                28677, 28951, 28950, 29223, 29222, 29221, 29494, 29493, 29766, 30039, 30038, 30037,
                30036, 30035, 30034, 30033, 30032, 30031, 30030, 30029
            ]
        );
        let expected = 30.0 * (15.0 + 4.0 * std::f64::consts::SQRT_2);
        assert!((channel.length - expected).abs() < 1e-10);
        indices.get_mut(&134).unwrap().reverse();
    }
}
