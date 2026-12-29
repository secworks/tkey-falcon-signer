package main

import (
	"bytes"
	"encoding/binary"
	"os"
	"path/filepath"
	"testing"

	"github.com/tillitis/tkeyclient"
)

type exchange struct {
	request []byte
	replies [][]byte
}

// scriptedDevice checks the request sequence and returns framed device replies.
type scriptedDevice struct {
	t       *testing.T
	script  []exchange
	next    int
	replies [][]byte
}

func (d *scriptedDevice) Write(frame []byte) error {
	d.t.Helper()
	if d.next >= len(d.script) || len(d.replies) != 0 {
		d.t.Fatalf("unexpected request %x", frame)
	}
	want := d.script[d.next]
	if !bytes.Equal(frame[1:], want.request) || int(frame[0]>>5) != (d.next+1)%4 {
		d.t.Fatalf("request %x differs from expected payload %x or frame ID", frame, want.request)
	}
	d.replies = want.replies
	d.next++
	return nil
}

func (d *scriptedDevice) ReadFrame(cmd tkeyclient.Cmd, id int) ([]byte, tkeyclient.FramingHdr, error) {
	d.t.Helper()
	if len(d.replies) == 0 || id != d.next%4 {
		d.t.Fatalf("unexpected response read for command %#x, frame ID %d", cmd.Code(), id)
	}
	frame := d.replies[0]
	d.replies = d.replies[1:]
	if frame[1] != cmd.Code() || len(frame) != 1+cmd.CmdLen().Bytelen() {
		d.t.Fatalf("unexpected response frame %x", frame)
	}
	return frame, tkeyclient.FramingHdr{}, nil
}

func signingExchanges(message, signature []byte) []exchange {
	sizeRequest := make([]byte, 32)
	sizeRequest[0] = 0x03
	binary.LittleEndian.PutUint32(sizeRequest[1:], uint32(len(message)))
	script := []exchange{{sizeRequest, [][]byte{{0, 0x04, 0, 0, 0}}}}
	for offset := 0; offset < len(message); offset += 127 {
		block := make([]byte, 128)
		block[0] = 0x05
		copy(block[1:], message[offset:])
		script = append(script, exchange{block, [][]byte{{0, 0x06, 0, 0, 0}}})
	}
	var frames [][]byte
	for offset := 0; offset < len(signature); offset += 126 {
		frame := make([]byte, 129)
		frame[1] = 0x08
		copy(frame[3:], signature[offset:])
		frames = append(frames, frame)
	}
	return append(script, exchange{[]byte{0x07}, frames})
}

func TestSignFilesInOneSession(t *testing.T) {
	dir := t.TempDir()
	key := bytes.Repeat([]byte{9}, publicKeySize)
	keyPath := filepath.Join(dir, "falcon-public.key")
	messages := [][]byte{{0}, bytes.Repeat([]byte{0xa5}, maxMessageSize)}
	var files []string
	var signatures [][]byte
	device := scriptedDevice{t: t}
	for i, message := range messages {
		path := filepath.Join(dir, []string{"first", "second"}[i])
		if err := os.WriteFile(path, message, 0600); err != nil {
			t.Fatal(err)
		}
		files = append(files, path)
		signature := bytes.Repeat([]byte{byte(i + 1)}, signatureSize)
		signatures = append(signatures, signature)
		device.script = append(device.script, signingExchanges(message, signature)...)
	}

	s := session{device: &device}
	if err := signInputs(&s, key, keyPath, files, nil, "raw", "raw"); err != nil {
		t.Fatal(err)
	}
	if device.next != len(device.script) || len(device.replies) != 0 {
		t.Fatal("client did not finish both exchanges")
	}
	checkFile := func(path string, expected []byte) {
		t.Helper()
		actual, err := os.ReadFile(path)
		if err != nil || !bytes.Equal(actual, expected) {
			t.Fatalf("%s: wrong contents or read error: %v", path, err)
		}
	}
	checkFile(keyPath, key)
	for i, path := range files {
		checkFile(path+".sig", signatures[i])
	}
	if err := signInputs(&s, key, keyPath, files, nil, "raw", "raw"); err == nil {
		t.Fatal("expected an error for an existing signature")
	}
	checkFile(files[0]+".sig", signatures[0])
}

func TestSignStandardInput(t *testing.T) {
	dir := t.TempDir()
	previousDir, err := os.Getwd()
	if err != nil {
		t.Fatal(err)
	}
	if err := os.Chdir(dir); err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() {
		if err := os.Chdir(previousDir); err != nil {
			t.Error(err)
		}
	})

	message := []byte("abc\n")
	signature := bytes.Repeat([]byte{1}, signatureSize)
	device := scriptedDevice{t: t, script: signingExchanges(message, signature)}
	s := session{device: &device}
	key := bytes.Repeat([]byte{9}, publicKeySize)
	if err := signInputs(&s, key, "falcon-public.key", []string{"-"}, bytes.NewReader(message), "raw", "raw"); err != nil {
		t.Fatal(err)
	}
	actual, err := os.ReadFile("stdin.sig")
	if err != nil || !bytes.Equal(actual, signature) {
		t.Fatalf("stdin.sig has wrong contents or a read error: %v", err)
	}
	if device.next != len(device.script) || len(device.replies) != 0 {
		t.Fatal("client did not finish the exchange")
	}
}

func TestRunBenchmark(t *testing.T) {
	identity := make([]byte, 31)
	copy(identity, "tk1 nbnc")
	identity[8] = 1

	frame := make([]byte, 33)
	frame[1] = 0x0e
	frame[3] = 7
	frame[4] = 128
	for i, sample := range []uint32{14, 11, 12, 16, 15, 13, 17} {
		binary.LittleEndian.PutUint32(frame[5+4*i:], sample)
	}

	device := scriptedDevice{t: t, script: []exchange{{[]byte{0x0d}, [][]byte{frame}}}}
	s := session{device: &device}
	if err := runBenchmark(&s, identity, "fndsa"); err != nil {
		t.Fatal(err)
	}
	if device.next != 1 || len(device.replies) != 0 {
		t.Fatal("client did not finish the benchmark exchange")
	}
	copy(identity, "tk1 flcn")
	if err := runBenchmark(&s, identity, "fndsa"); err == nil {
		t.Fatal("expected rejection of the regular device app")
	}
}

func TestSignerUSS(t *testing.T) {
	t.Parallel()
	const prefix = "tkey-falcon-signer:v1:falcon-padded-512\x00"
	if got := signerUSS(nil); string(got) != prefix {
		t.Errorf("without user USS: got %q, want %q", got, prefix)
	}
	const userUSS = "user\x00USS\n\xff"
	if got := signerUSS([]byte(userUSS)); string(got) != prefix+userUSS {
		t.Errorf("with user USS: got %q, want %q", got, prefix+userUSS)
	}
}
