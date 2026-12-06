function y = add_awgn(x,Eb,EbNo_dB)

if(Eb<=0)
    error('invalid bit energy')
end
EbNo=10^(EbNo_dB/10);
No= Eb/EbNo;
sigma= sqrt(No/2);
noise= sigma*(randn(size(x))+1j*randn(size(x)));
y = x+noise;
end