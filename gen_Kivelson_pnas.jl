using ITensors, ITensorMPS
using JSON3
using HDF5
include("Random_MPS.jl")
include("Hamiltonian.jl")
include("My_Observer.jl")
include("Strpe_MPS.jl")



function main()

	Nx = parse(Int, "#Nx#")
	Ny = parse(Int, "#Ny#")
	dt = parse(Float64, "#dt#")
	U = parse(Float64, "#U#")
	t = parse(Float64, "#t#")
	println(Nx, "  ", Ny, "  ", dt, "  ", t, "   ", U)
	Seed = 1264798

	N = Nx * Ny






	maxdim1 = [8000, 10000]

	# Calculate the length of the new array
	maxdim_length = length(maxdim1) * 4

	# Initialize an uninitialized array of type Integer with the calculated length
	maxdim = Array{Int}(undef, maxdim_length)

	# Fill the array using a for loop
	index = 1
	for element in maxdim1
		for _ in 1:4
			maxdim[index] = element
			index += 1
		end
	end

	index = 1



	nsweeps = length(maxdim)







	cutoff = [1E-17]
	#noise = [1E-6, 1E-7, 1E-8, 0.0]
	if maxdim[1] <= 1000



		sites = siteinds("Electron", N; conserve_qns = true, conserve_sz = true)



		#Doping
		delta = 1 // 8  # Use rational arithmetic for exact calculations
		#holes = 12 for 24 * 4 system
		hxs1 = Vector{Int}(undef, 12)
		hys1 = Vector{Int}(undef, 2)
		hxs1[1] = 2
		hxs1[2] = 6
		hxs1[3] = 10
		hxs1[4] = 14
		hxs1[5] = 18
		hxs1[6] = 22
		hxs1[7] = 26
		hxs1[8] = 30
		hxs1[9] = 34
		hxs1[10] = 38
		hxs1[11] = 42
		hxs1[12] = 46




		hys1[1] = 1
		hys1[2] = 4






		state = StripesMPS(N, Nx, Ny, hxs1, hys1)




		# Initialize wavefunction to a random MPS
		# of bond-dimension 10 with same quantum
		# numbers as `state`
		psi0 = random_mps(sites, state)


	else



		f = h5open("Final_MPS_1_8_HFS.h5", "r")
		psi0 = read(f, "psi", MPS)
		close(f)



		#Constructs the Site indices from the MPS
		sites = siteinds(psi0)



	end






	# construct a square lattice
	lattice = square_lattice(Nx, Ny; yperiodic = true)


	# construct the Hamiltonian
	H = Hamiltonian(t, U, dt, lattice, sites, Nx, Ny)







	st = "Sz"
	nt = "ntot"
	Prt = "Pair_Corr"

	Sz_observer = MYObserver([st, nt, Prt], sites, energy_tol = 1E-20)
	println("Starting DMRG sweeps")
	energy, psi = dmrg(H, psi0; nsweeps, observer = Sz_observer, maxdim, cutoff, write_when_maxdim_exceeds = 4000)
	@show energy



	open("Szs_1_8_HFS.txt", "a") do file
		for Szs in (measurements(Sz_observer)[st])
			println(file, join(Szs, " "))
		end
	end



	open("Ntot_1_8_HFS.txt", "a") do file
		for Szs in (measurements(Sz_observer)[nt])
			println(file, join(Szs, " "))
		end
	end




	open("Pair_1_8_HFS.txt", "a") do file
		for Szs in (measurements(Sz_observer)[Prt])
			println(file, join(Szs, " "))
		end
	end



	f = h5open("Final_MPS_1_8_HFS.h5", "w")
	write(f, "psi", psi)
	close(f)


	return nothing



end

main()
