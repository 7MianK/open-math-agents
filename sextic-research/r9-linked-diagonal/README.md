# Remaining elliptic factors on the linked plane sextic

For ax⁶+by⁶+cz⁶=0 work in the chart z=1. With U=xy and V=ax⁶−by⁶ we have V²=c²−4abU⁶. Away from xy=0 this gives the elliptic point

    X=c²/U²,   Y=c² V/U³,   Y²=X³−4ab c⁴.

The three choices of c give the three character factors of type (1,1,4). Together with six factors of type (1,2,3) and the squared-coordinate Fermat cubic Jacobian, these account for the ten elliptic dimensions of the smooth plane sextic. For the last linked equation put (a,b,c)=(S,D,−1), with S−D=4853⁶. In the order c=S,D,−1 the three global root numbers are +1,−1,+1, and each curve has trivial rational torsion. Root numbers alone do not determine their ranks. Their Mordell coefficients are 4SD c³, so they share a cubic splitting algebra. [Reproduction](project.gp)

For c=S take x=V₀/U₀ and y=Z₀/U₀ in the original relation SU₀⁶+DV₀⁶=Z₀⁶, so the other coefficients are D and −1. The three-isogeny class represented by Y+2S²√D is S²(Z₀³+√D V₀³)²/(Z₀V₀)³. This supplies the same class information as the direct real quadratic element descent, up to the fixed factor S² and squaring. The c=−1 factor has coefficient −4SD and uses the imaginary quadratic field Q(√−SD).
